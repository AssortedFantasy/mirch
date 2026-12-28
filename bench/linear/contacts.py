"""Measure weak contacts, including deck construction and consumption."""
import argparse
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile
from time import perf_counter_ns


def junctions(n):
    wire = "".join(f"R{side}{i} {side}{i} {side}{i+1} {.209/n:.18g}\n"
                   for side in ("p", "q") for i in range(n))
    return f"""Iload 0 bus pwl(0 0 1u .65)
V1 bus p0 0
V2 bus q0 0
{wire}D1 p{n} 0 cold
D2 q{n} 0 cold
.model cold d is=1e-14 rth=325 cth=1u
.temp -40
.tran to=1u maxstep=2n rtol=1e-5 atol=1e-8
.measure i1 i(V1) at=1u
.measure i2 i(V2) at=1u
.measure voltage v(bus) at=1u
.measure trip i(V1) rise=1 level=.2
"""


def weak(n):
    wire = "".join(f"R{i} n{i} n{i+1} 1\n" for i in range(n))
    return f"""Iload 0 n0 pwl(0 0 1n 1e-20)
{wire}Rend n{n} p 1
Rreturn p 0 1e20
Cret p 0 1e-29
.tran method=bdf to=1n maxstep=2p
.measure middle v(p) at=500p
.measure finish v(p) at=1n
"""


def run(binary, case, mode):
    start = perf_counter_ns()
    data = (junctions(24 if mode == "edit" else 1) if case == "junctions"
            else weak(64 if mode == "edit" else 16))
    cmd = [binary, "--generic"]
    scales = [1.]
    if mode == "sweep":
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"contacts.cir"
            path.write_text(data)
            batch = f'base "{path}"\n'
            for i, scale in enumerate((.8, 1.2)):
                scales.append(scale)
                value = .209*scale
                edit = (f"Rp0.r={value} Rq0.r={value}" if case == "junctions"
                        else f"Rreturn.r={scale*1e20}")
                batch += f"edit{i} - {edit}\n"
            out = subprocess.check_output([*cmd, "--batch", "--reuse"], input=batch, text=True)
    else:
        out = subprocess.check_output([*cmd, "-"], input=data, text=True)
    rows = [json.loads(line) for line in out.splitlines()]
    values = [{k: q["value"] for k, q in row["results"].items()} for row in rows]
    elapsed = perf_counter_ns() - start
    for row, v, s in zip(rows, values, scales, strict=True):
        if row["status"] != "ok" or row["stats"]["worst_backward_error"] > 1e-10:
            raise ValueError(row)
        if case == "junctions":
            # Identical branches halve every sample of the source ramp.
            targets = {"i1": .325, "i2": .325, "trip": 1e-6*.2/.325}
            tol = 1e-10
        else:
            # C dV/dt + V/R = (1e-20 A) t/(1 ns). The ideal current
            # source imposes that current independently of wire length.
            targets = {k: s*(u+s*math.expm1(-u/s)) for k, u in (("middle", .5), ("finish", 1.))}
            tol = 1e-6
        for name, expected in targets.items():
            if not math.isclose(v[name], expected, rel_tol=tol):
                raise ValueError(f"{case}/{mode} {name}: {v[name]} vs {expected}")
    return dict(ns=elapsed, values=values, stats=[r["stats"] for r in rows])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, default=Path("out/mirch"))
    parser.add_argument("--old", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    rng = random.Random(479)
    for case in ("junctions", "weak"):
        for mode in ("cold", "sweep", "edit"):
            for rep in range(args.repeats):
                engines = [("native", args.native)]
                if args.old:
                    engines.append(("old", args.old))
                rng.shuffle(engines)
                for engine, binary in engines:
                    print(json.dumps(dict(case=case, mode=mode, rep=rep, engine=engine,
                                          **run(binary, case, mode))), flush=True)


if __name__ == "__main__":
    main()
