"""Compare reverse junction area scaling with literal parallel devices."""

import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


def measure(exe, engine, forward, area, copies):
    vc, ve = (0.6, 0) if forward else (0, 0.6)
    card = f"Vb b 0 0.6\nVc c 0 {vc}\nVe e 0 {ve}\n.model n npn (is=7f bf=100 br=4)\n"
    card += "".join(f"Q{i} c b e n area={area}\n" for i in range(1,copies+1))
    flags = []
    if engine == "mirch":
        card += ".op\n.measure bias i(Vb)\n"
    elif engine == "ngspice":
        flags = ["-n","-b"]
        card = "area\n" + card + """.option gmin=1e-20
.control
op
set numdgt=17
print i(vb)
.endc
"""
    else:
        card = "area\n" + card + ".options device gmin=1e-20\n.op\n.print dc format=csv precision=17 i(vb)\n"
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "area.cir"
        path.write_text(card + ".end\n")
        p = subprocess.run([exe,*flags,path.name], cwd=tmp, capture_output=True,
                           env=dict(os.environ, OMP_NUM_THREADS="1"), text=True, timeout=10)
        if p.returncode or re.search(r"(?im)^\s*(error|fatal|warning)", p.stderr):
            raise ValueError(f"{engine} failed {p.stderr[:400]} {p.stdout[-400:]}")
        if engine == "mirch":
            return -json.loads(p.stdout)["results"]["bias"]["value"]
        if engine == "ngspice":
            match, = re.findall(r"^i\(vb\) = (\S+)$", p.stdout, re.M)
            return -float(match)
        name, value = path.with_suffix(".cir.csv").read_text().splitlines()
        if name.upper() != "I(VB)":
            raise ValueError(name)
        return -float(value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--xyce", type=Path)
    valid = True
    for engine, exe in vars(parser.parse_args()).items():
        if not exe:
            continue
        # Pin each implementation's own k/q to separate historical constants
        # from the geometry question. The ratio check does not need k/q.
        kq = 1.3806226e-23/1.6021918e-19 if engine == "xyce" else 1.38064852e-23/1.6021766208e-19
        for forward in (True, False):
            unit, doubled, pair = [measure(exe.resolve(),engine,forward,a,n)
                                   for a,n in [(1,1),(2,1),(1,2)]]
            predicted = 7e-15*math.expm1(.6/(300.15*kq))/(100 if forward else 4)
            close = lambda x,y: math.isclose(x,y,rel_tol=1e-9,abs_tol=1e-17)
            ok = close(unit,predicted) and close(pair,2*unit) and close(doubled,pair)
            print(json.dumps(dict(engine=engine, bias="forward" if forward else "reverse",
                                  unit_A=unit, area2_A=doubled, parallel_A=pair, exact_A=predicted,
                                  status="ok" if ok else "mismatch"), allow_nan=False))
            valid &= ok
    return int(not valid)


if __name__ == "__main__":
    raise SystemExit(main())
