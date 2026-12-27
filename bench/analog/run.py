"""Time end-to-end feedback measurements from generation through result parsing."""

import argparse
import json
import math
from pathlib import Path
import random
import re
import resource
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter_ns


ENV = dict(PATH="/usr/bin:/bin", LC_ALL="C", NGSPICE_MEAS_PRECISION="16",
           OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
# c2 in fF, number of series resistors in the 10 Meg branch.
CASES = {"cold": [(100,1)],
         "sweep": [(100+j/10,1) for j in range(-4,5)],
         "edit": [(100,n) for n in (1,2,4,1)]}
SETTINGS = {"coarse": ("3n","0.001"), "medium": ("1n","0.0001"), "fine": ("0.2n","1e-7")}
LEVEL = "0.001000090000099999"
KEYS = ["depart","returnx","fifth"]
MEAS = [f"tran depart when v(y)={LEVEL} rise=1 td=155n",
        f"tran returnx when v(y)={LEVEL} fall=1 td=155n",
        "tran fifth max v(y) from=175n to=187.5n"]


def oracle(case):
    # Independent scalar second-order closed-loop step response.
    t1, t2 = .001, case[0]*1e-10
    alpha = .5*(1/t1+1/t2)
    omega = math.sqrt(100001/(t1*t2)-alpha*alpha)
    dc = .001*100000/100001

    def value(t):
        return dc*(1-math.exp(-alpha*t) *
                   (math.cos(omega*t)+alpha/omega*math.sin(omega*t)))

    def root(k):
        a,b = k*math.pi/omega, (k+1)*math.pi/omega
        rising = k == 4
        if not min(value(a),value(b)) < float(LEVEL) < max(value(a),value(b)):
            raise ValueError("missing fifth-peak bracket")
        for _ in range(65):
            c = (a+b)/2
            if (value(c)<float(LEVEL)) == rising:
                a = c
            else:
                b = c
        return (a+b)/2

    return [root(4),root(5),value(5*math.pi/omega)]


def devices(case):
    cap,n = case
    nodes = ["x"]+[f"r{i}" for i in range(1,n)]+["0"]
    branch = [f"Rs{i} {a} {b} {1e7/n}" for i,(a,b) in enumerate(zip(nodes,nodes[1:]))]
    return ["* Feedback settling", "V1 in 0 1m", "G1 0 x in y 100u", *branch,
            "C1 x 0 100p ic=0", "G2 0 y x 0 1m", "R2 y 0 100k", f"C2 y 0 {cap}f ic=0"]


def commands(engine, workload, setting, binary):
    cases = CASES[workload]
    step, tol = SETTINGS[setting]
    sweep = workload == "sweep"

    def write(path, lines):
        Path(path).write_text("\n".join([*lines,".end",""]), encoding="ascii")
        return path

    def reference(case):
        return [*devices(case),f".tran 1n 400n 0 {step} uic"]

    if engine in ["direct","generic"]:
        args = ["--generic"] if engine == "generic" else []
        requests = []
        for i, case in enumerate(cases):
            if i == 0 or not sweep:
                path = write(f"d{i}.cir", [*devices(case),
                    f".tran to=400n init=given maxstep={step} rtol={tol}",
                    f".measure depart v(y) rise=1 level={LEVEL} from=155n",
                    f".measure returnx v(y) fall=1 level={LEVEL} from=155n",
                    ".measure fifth v(y) max from=175n to=187.5n"])
            requests.append(f"c{i} {path}" + (f" C2.c={case[0]}f" if sweep else ""))
        if len(cases) == 1:
            yield [binary,*args,path],None
        else:
            yield [binary,*args,"--batch"],"\n".join(requests)+"\n"
    elif engine == "ngspice":
        def circuit(case):
            return [*reference(case),f".option klu reltol={tol}"]

        if len(cases) == 1:
            deck = [*circuit(cases[0]),*[".measure "+m for m in MEAS],
                    ".measure tran tstop max time"]
        else:
            deck = circuit(cases[0]) if sweep else ["* Multiple netlists"]
            deck.append(".control")
            for i,case in enumerate(cases):
                if sweep:
                    deck.append(f"alter C2={case[0]}f")
                else:
                    deck.append("source "+write(f"d{i}.cir",circuit(case)))
                deck.extend(["run",*["meas "+m for m in MEAS],
                             "let tstop=time[length(time)-1]", "print tstop"])
                if not sweep:
                    deck.append("remcirc")
            deck.extend(["quit",".endc"])
        yield [binary,"-n","-b",write("ng.cir",deck)],None
    else:
        for i,case in enumerate(cases[:1] if sweep else cases):
            deck = [*reference(case),f".options timeint reltol={tol}"]
            if sweep:
                deck.append(".step C2:C list "+" ".join(f"{v}f" for v,_ in cases))
            deck.extend(".measure "+m+" precision=16" for m in MEAS)
            yield [binary,"-quiet",write(f"d{i}.cir",deck)],None


def run(engine, binary, work, setting):
    import os
    with tempfile.TemporaryDirectory() as directory:
        os.chdir(directory)
        begin = perf_counter_ns()
        output = []
        for command, stdin in commands(engine,work,setting,binary):
            sim = subprocess.run(command, input=stdin, text=True, env=ENV,
                                 capture_output=True, timeout=30)
            if sim.returncode:
                raise RuntimeError((sim.stderr+sim.stdout)[-800:])
            output.append(sim.stdout)
        data = "\n".join(output)
        count = len(CASES[work])
        if engine in ["direct","generic"]:
            rows = [json.loads(line) for line in data.splitlines() if line.strip()]
            method = "sdirk2" if engine == "generic" else "linear-flow"
            if any(r["stats"]["method"] != method for r in rows):
                raise RuntimeError("unexpected solver dispatch")
            answer = [[r["results"][k]["value"] for k in KEYS] for r in rows]
        else:
            if engine == "ngspice":
                if data.count("Using KLU as Direct Linear Solver") != count:
                    raise RuntimeError("KLU not confirmed")
                times = re.findall(r"^tstop\s*=\s*(\S+)",data,re.M)
            else:
                times = re.findall(r"Measure End Time\s*=\s*(\S+)",data)
            if sum(abs(float(t)-400e-9)<1e-18 for t in times) != count*(1 if engine=="ngspice" else 2):
                raise RuntimeError("missing transient end")
            fields = re.findall(r"^(depart|returnx|fifth)\s*=\s*(\S+)", data,re.M|re.I)
            if [k.lower() for k,_ in fields] != KEYS*count:
                raise RuntimeError(f"incomplete measurements {fields[:5]}")
            answer = [[float(v) for _,v in fields[j:j+3]] for j in range(0,len(fields),3)]
        if len(answer) != count or not all(math.isfinite(v) for row in answer for v in row):
            raise RuntimeError("invalid result")
        ns = perf_counter_ns()-begin
    return {"ns":ns,"maxrss_kib":resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            "measurements":answer}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--refs", type=Path, help="override the reference bin directory (see docs/references.md)")
    parser.add_argument("--engines", nargs="+", choices=("direct", "generic", "ngspice", "xyce"),
                        default=["direct","generic","ngspice","xyce"])
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--output", type=Path, default=Path("out/feedback.jsonl"))
    parser.add_argument("--worker", nargs=4, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        try:
            result = run(*args.worker)
        except Exception as exc:
            result = {"failure":str(exc)}
        print(json.dumps(result,allow_nan=False))
        return
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from bench.refpaths import reference_bins
    binaries = dict(direct=args.mirch, generic=args.mirch, **reference_bins(parser, args.engines, args.refs))
    jobs = [(w,e,s) for w in CASES for e in args.engines
            for s in (["medium"] if e == "direct" else SETTINGS)]
    records = {j:[] for j in jobs}
    randomizer = random.Random(74191)
    with args.output.open("w") as log:
        for _ in range(args.repeat):
            randomizer.shuffle(jobs)
            for work,engine,setting in jobs:
                cmd = [sys.executable,__file__,"--worker",engine,
                       str(binaries[engine].resolve()),work,setting]
                row = json.loads(subprocess.check_output(cmd,text=True))
                row.update(work=work,engine=engine,setting=setting)
                if "failure" not in row:
                    errors = [[abs(x-y) for x,y in zip(line,oracle(case))]
                              for line,case in zip(row["measurements"],CASES[work])]
                    row["time_ps"] = max(max(line[:2]) for line in errors)*1e12
                    row["peak_nv"] = max(line[2] for line in errors)*1e9
                    row["pass"] = row["time_ps"] <= 500 and row["peak_nv"] <= 5
                records[work,engine,setting].append(row)
                print(json.dumps(row),file=log,flush=True)
    print("work engine setting pass/n p50_ms max_ps max_nV maxrss_KiB")
    for key,rows in records.items():
        ok = [r for r in rows if r.get("pass")]
        complete = [r for r in rows if "ns" in r]
        print(*key, f"{len(ok)}/{len(rows)}",end=" ")
        if complete:
            print(f"{median(r['ns'] for r in complete)/1e6:.3f}",
                  f"{max(r['time_ps'] for r in complete):.6g}",
                  f"{max(r['peak_nv'] for r in complete):.6g}",
                  max(r["maxrss_kib"] for r in complete))
        else:
            print(rows[0]["failure"][:160])


if __name__ == "__main__":
    main()
