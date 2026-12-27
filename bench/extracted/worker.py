"""One cold call including deck construction and result consumption."""

import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile


def generate(out, m, n, ratio, family, step, edit, element, stagger):
    spice = family in ("xyce", "ng")
    if spice:
        print("Coupled wire extraction", file=out)
    wires(out,m,n,ratio,edit,element,stagger)
    if spice:
        if family == "ng":
            print(".option klu", file=out)
        exact = " minval=1e-21" if family == "xyce" else ""
        init = "" if stagger else " UIC"
        print(f""".tran 1p 5u 0 {step}n{init}
.measure tran edge WHEN v(a0_{n})=0.5 rise=1
.measure tran peak MAX v(a1_{n})
.measure tran va FIND v(a0_{n}) AT=1u{exact}
.measure tran vb FIND v(a1_{n}) AT=1u{exact}
.measure tran qa INTEG i(V0) FROM=0 TO=5u
.measure tran qb INTEG i(V1) FROM=0 TO=5u
.end""", file=out)
    else:
        opts = f" maxstep={step}n rtol=1e-3 atol=1e-7" if family == "generic" else ""
        init = "" if stagger else " init=given"
        print(f""".tran to=5u{init}{opts}
.measure edge v(a0_{n}) rise=1 level=0.5
.measure peak v(a1_{n}) max
.measure va v(a0_{n}) at=1u
.measure vb v(a1_{n}) at=1u
.measure qa i(V0) integral
.measure qb i(V1) integral""", file=out)


def wires(out,m,n,ratio,edit,element,stagger=False,pulse=None):
    r, c = 1000/n, 1e-9/n
    for j in range(m):
        source = str(int(not j))
        if stagger and j<2:
            source = ("PWL(0 0 250n 1)", "PWL(0 1 600n 1 800n 0)")[j]
        if j==0 and pulse:
            source=pulse
        print(f"V{j} a{j}_0 0 {source}", file=out)
        for i in range(1, n+1):
            z = r*edit if element == "series" and j == 0 and i == 1 else r
            shunt = c*edit if element == "shunt" and j == 0 and i == 1 else c
            print(f"R{j}_{i} a{j}_{i} a{j}_{i-1} {z}", file=out)
            if shunt:
                print(f"C{j}_{i} a{j}_{i} 0 {shunt}", file=out)
            if j:
                cap = ratio*c*(edit if element == "coupling" and i == j == 1 else 1)
                if cap:
                    print(f"Cx{j}_{i} a{j}_{i} a{j-1}_{i} {cap}", file=out)


def execute(binary, engine, m, n, ratio, timeout, edit, element, stagger):
    family, _, step = engine.partition("-")
    with tempfile.TemporaryDirectory() as td:
        path = Path(td)/"wire.cir"
        with path.open("w") as f:
            generate(f, int(m), int(n), float(ratio), family, step, float(edit), element, bool(int(stagger)))
        flags = {"extract": ["--extract"], "generic": ["--generic"],
                 "ng": ["-n","-b"], "xyce": []}[family]
        cmd = [binary, *flags, path.name]
        try:
            p = subprocess.run(cmd, cwd=td, capture_output=True, text=True, timeout=float(timeout))
        except subprocess.TimeoutExpired:
            return dict(error="timeout", cmd=cmd)
        out = dict(cmd=cmd, code=p.returncode, bytes=path.stat().st_size)
        if p.returncode:
            out["error"] = (p.stderr+p.stdout)[:1024]
            return out
        if family in ("extract", "generic"):
            data = json.loads(p.stdout)
            out["stats"] = data["stats"]
            if data["status"] != "ok":
                return dict(**out, error=p.stdout[:1024])
            values = {k:v["value"] for k,v in data["results"].items() if v["status"] == "ok"}
        else:
            log = p.stdout if family=="ng" else Path(str(path)+".mt0").read_text()
            if family == "ng" and "Using KLU" not in log:
                return dict(**out, error="KLU not selected")
            values = {k.lower():float(v) for k,v in re.findall(
                r"^(edge|peak|va|vb|qa|qb)\s*=\s*([.0-9e+-]+)", log, re.I|re.M)}
            steps = re.findall(r"(?:No. of Data Rows :|Number Successful Steps Taken:)\s*(\d+)",
                              p.stdout)
            out["stats"] = {"rows_or_steps": int(steps[-1]) if steps else None}
        out["values"] = values
        if len(values)!=6 or not all(math.isfinite(v) for v in values.values()):
            out["error"] = (p.stderr+p.stdout)[-1024:]
        return out


if __name__ == "__main__":
    row = execute(*sys.argv[1:])
    row["child_kib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    row["script_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps(row, allow_nan=False))
