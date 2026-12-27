"""Locate the loss of a latch perturbation, from original KCL through rounding."""
import argparse
import json
import math
from pathlib import Path
import subprocess


def startup(exe, amp, early, step=None):
    text = (Path(__file__).resolve().parents[1]/"latch.cir").read_text()
    text = text.replace("0.500000001","0.5").replace("0.499999999","0.5").replace("30n","12n")
    if step:
        text = text.replace("init=given",f"init=given maxstep={step}")
    source = f"I1 0 a {amp}\n"
    deck = source+text if early else text+source
    p = subprocess.run([exe,"-"],input=deck,capture_output=True,text=True,timeout=10)
    if p.returncode:
        return {"I":amp, "order":"pre" if early else "post","diagnostic":p.stderr.strip()}
    header,row0,row = [json.loads(line) for line in p.stdout.splitlines()[1:4]]
    i = header["names"].index("a")
    j = header["names"].index("b")
    h,g = row["t"],header["gamma"]
    z = h*1e9
    # Scalar SDIRK2 response to a constant forcing from zero.
    first = g*h*amp/1e-12/(1-g*z)
    last = h*amp/1e-12*(1-g*g*z)/(1-g*z)**2
    terms = [2e-3*(.5-.25)**2/2,-2e-3*(.5-.25)**2/2]
    terms.insert(0 if early else 2,-amp)
    naive = 0.
    for value in terms:
        naive += value
    return {"I":amp,"order":"pre" if early else "post","h":h,
            "ordinary_kcl":naive,"compensated_kcl":math.fsum(terms),
            "exact_first":first,"computed_first":row["first"][i]-row["first"][j],
            "exact_last":last,"computed_last":row["last"][i]-row["last"][j],
            "rounded":row["x"][i]-row["x"][j],
            "continuous":amp*1e3*math.expm1(z)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver",type=Path,default=Path("out/trajectory"))
    parser.add_argument("--step")
    args = parser.parse_args()
    for value in [1e-18,1e-20,1e-22]:
        for pre in [True,False]:
            print(json.dumps(startup(args.solver,value,pre,args.step)))
