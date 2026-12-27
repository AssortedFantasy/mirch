"""Pulse rank and finite rollout control with identical analytic RC sections."""

import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

from worker import wires


PERIOD=2**-16
COUNT=10**9


def run(binary,m,n,cycles):
    p=PERIOD
    if cycles==COUNT:
        pulse=f"PULSE(0 1 0 {p/16} {p/16} {3*p/8} {p})"
    else:
        points=[]
        for k in range(cycles):
            for t,v in ((0,0),(1,1),(7,1),(8,0)):
                points.extend([str(p*(k+t/16)),str(v)])
        pulse="PWL("+" ".join(points)+")"
    with tempfile.TemporaryDirectory() as td:
        path=Path(td)/"wire.cir"
        with path.open("w") as deck:
            wires(deck,m,n,.5,3.,"coupling",pulse=pulse)
            print(f""".tran to={cycles*p}
.measure first v(a0_{n}) rise=1 level=.5
.measure last v(a0_{n}) rise={cycles} level=.5
.measure final v(a0_{n}) at={cycles*p}
.measure victim v(a1_{n}) rise={cycles} level=.05
.measure peak v(a1_{n}) max
.measure dip v(a1_{n}) min
.measure charge i(V0) integral
.measure hold v(a0_{n}) integral""",file=deck)
        child=subprocess.run([binary,"--extract",path],text=True,capture_output=True,timeout=90)
        if child.returncode:
            raise ValueError(child.stdout+child.stderr)
        data=json.loads(child.stdout)
        expected="coupled-periodic" if cycles==COUNT else "coupled-edit-pwl"
        if data["status"]!="ok" or data["stats"]["method"]!=expected:
            raise ValueError(data)
        data["cycles"]=cycles
        data["child_kib"]=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        return data


def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch",default="out/mirch")
    parser.add_argument("--wires",type=int,default=32)
    parser.add_argument("--sections",type=int,default=128)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    reference=None
    with args.output.open("w") as f:
        for cycles in (4,8,COUNT):
            cmd=[sys.executable,__file__,"worker",args.mirch,
                 str(args.wires),str(args.sections),str(cycles)]
            start=time.perf_counter_ns()
            row=json.loads(subprocess.check_output(cmd))
            row["wall_ns"]=time.perf_counter_ns()-start
            print(json.dumps(row),file=f,flush=True)
            values={k:v["value"] for k,v in row["results"].items()}
            if reference:
                for k,v in values.items():
                    expected=reference[k]
                    if k in ("last","victim"):
                        expected+=(cycles-4)*PERIOD
                    if k=="hold":
                        expected+=(cycles-4)*PERIOD*7/16
                    unit=row["results"][k]["unit"]
                    tolerance=max(4*math.ulp(expected),dict(V=1e-8,C=1e-15,s=2e-12).get(unit,2e-12))
                    if not abs(expected-v)<=tolerance:
                        raise AssertionError(f"{cycles} {k} {v} vs {expected} +/- {tolerance}")
            else:
                reference=values
            print(f'{cycles} cycles {row["wall_ns"]/1e9:.4f} s {row["child_kib"]/1024:.1f} MiB')


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="worker":
        print(json.dumps(run(sys.argv[2],*map(int,sys.argv[3:]))))
    else:
        main()
