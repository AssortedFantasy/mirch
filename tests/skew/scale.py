"""Time fresh script launches and evaluate every returned PWL delay."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time

DECK = Path(__file__).with_name("overlap.cir")
FIRST = "Va a 0 pwl(0 0 1n 0 1.01n 1 10n 1)"
BUDGET = 1e-6


def width(j, n, different):
    return .005+.010*(j+.5)/n if different else .01


def worker(binary, n, different):
    sources = "\n".join(f"Va{j} a{j} 0 pwl(0 0 1n 0 {1+width(j,n,different):.17g}n 1 10n 1)"
                        for j in range(n))
    caps = "\n".join(f"Ca{j} a{j} v {1e-15/n:.17g}" for j in range(n))
    deck = DECK.read_text().replace(FIRST,sources).replace("Cax a v 1f",caps)
    command = [binary,"--skew","-","--all","0:2n","--gap","1u"]
    proc = subprocess.run(command,input=deck,text=True,capture_output=True,timeout=120)
    if proc.returncode:
        raise RuntimeError(f"--worker {n} {int(different)} failed {proc.stderr}")
    got = json.loads(proc.stdout)
    w = got["witness"]
    launch = {k.lower():v for k,v in w.pop("delays").items()}
    if len(launch)!=n+1 or not all(0<=s<=2e-9 for s in launch.values()):
        raise ValueError("missing or illegal delays")
    # Re-evaluate the legal schedule in closed form, including all output
    # consumption and this independent check in the launch time.
    def value(j):
        t = max(0.,(w["time"]-launch[f"va{j}"])*1e9-1)
        d = width(j,n,different)
        return .25/n/d * (math.exp(-max(0.,t-d))-math.exp(-t))
    t = max(0.,(w["time"]-launch["vb"])*1e9-1)
    x = max(0.,t-.01)
    got["replayed"] = (math.fsum(value(j) for j in range(n)) +
                       50*((1+x)*math.exp(-x)-(1+t)*math.exp(-t)))
    got["child_peak_kib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    got["deck_sha256"] = hashlib.sha256(deck.encode()).hexdigest()
    print(json.dumps(got))


def peak(n, different):
    # At the common peak every direct ramp ends and the buffered branch
    # reaches its stationary point. All these delays are in [0,2] ns.
    z = -.01/math.expm1(-.01)
    def tail(t):
        return (1+t)*math.exp(-t)
    ramps = (width(j,n,different) for j in range(n))
    return (math.fsum(-.25/n*math.expm1(-d)/d for d in ramps) +
            50*(tail(z-.01)-tail(z)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--worker", nargs=2, type=int)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.worker:
        worker(args.binary,*args.worker)
        return
    suite = [(1,False),(128,True),(16384,False)]
    runs = []
    binary = hashlib.sha256(args.binary.read_bytes()).hexdigest()
    revision = subprocess.check_output(["git","rev-parse","HEAD"], text=True).strip()
    for k in range(args.repeat):
        for n, different in suite[k%3:] + suite[:k%3]:
            expect = peak(n,different)
            cmd = [sys.executable,__file__,args.binary,"--worker",str(n),str(int(different))]
            before = time.perf_counter_ns()
            data = json.loads(subprocess.check_output(cmd))
            data["wall_ns"] = time.perf_counter_ns()-before
            data["n"],data["different"],data["expected"] = n,different,expect
            if not (data["lower"]-1e-13 <= expect <= data["upper"]+1e-13 and
                    data["upper"]-data["lower"]<=BUDGET and
                    abs(data["replayed"]-expect)<=BUDGET and
                    data["witness"]["lower"]-1e-13 <= data["replayed"]
                    <= data["witness"]["upper"]+1e-13):
                raise ValueError(data)
            runs.append(data)
    for n, different in suite:
        case = [r for r in runs if r["n"]==n]
        ms = [r["wall_ns"]/1e6 for r in case]
        print(f"{n+1} drivers, {case[0]['stats']['responses']} responses, "
              f"{statistics.median(ms):.3f} ms [{min(ms):.3f}, {max(ms):.3f}], "
              f"{max(r['child_peak_kib'] for r in case)} KiB, "
              f"{max(r['upper']-r['lower'] for r in case):.5g} V gap")
    if args.output:
        args.output.write_text(json.dumps(dict(revision=revision,binary_sha256=binary,
                                               runs=runs),indent=2)+"\n")


if __name__=="__main__":
    main()
