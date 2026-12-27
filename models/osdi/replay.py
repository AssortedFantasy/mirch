"""Replay repeated CMG biases, edit one rail, restore, then add a new gate."""
import argparse
import json
import math
from pathlib import Path
import statistics
import subprocess
import tempfile
import time

COUNT = 4096


def deck(modes, grouped, geometries=1):
    lines = ["Vd d 0 0.7", ".model nf nmos (level=111 rdsmod=2)"]
    for i in range(modes):
        gate = 0.8 - i*0.7/max(modes-1, 1)
        lines.append(f"V{i} n{i} 0 {gate:.17g} ac 1")
    order = range(COUNT)
    if grouped:
        order = sorted(order, key=lambda j: j % modes)
    for k in order:
        # One complete gate cycle per geometry. Index by device identity
        # so the grouped control changes order alone.
        fins = 2 + ((k // modes) % geometries) / geometries
        lines.append(f"M{k} d n{k%modes} 0 0 nf l=30n nfin={fins:.17g}")
    return "\n".join(lines) + "\n"


def run(root, solver, model, modes, grouped=False, geometries=1):
    start = time.perf_counter()
    body = deck(modes, grouped, geometries)
    tail = ".ac freq=1g\n.measure x i(Vd) real\n.measure y i(Vd) imag\n.end\n"
    (root/"base.cir").write_text(body+tail)
    extra = "Vextra p 0 0.61 ac 1\nMextra d p 0 0 nf l=30n nfin=2\n"
    (root/"added.cir").write_text(body+extra+tail)
    script = "first base.cir\nchange - V0.dc=0.73\nback -\nedit added.cir\n"
    cmd = ["/usr/bin/time", "-f", "%M", "-o", "memory", solver,
           "--osdi", model, "--batch", "--reuse"]
    process = subprocess.run(cmd, cwd=root, input=script, text=True, timeout=30, capture_output=True)
    if process.returncode:
        raise ValueError(f"{solver} failed {process.stderr[:500]}")
    rows = [json.loads(line) for line in process.stdout.splitlines()]
    if ([row["case"] for row in rows] != ["first", "change", "back", "edit"]
            or any(row["status"] != "ok" for row in rows)):
        raise ValueError("missing or failed case")
    result = [[r["results"][k]["value"] for k in ("x", "y")] for r in rows]
    if result[0] != result[2] or result[0] in (result[1],result[3]):
        raise ValueError(f"expected change, recovery and new gate, got {result}")
    rss = int((root/"memory").read_text())
    return time.perf_counter()-start, rss, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--geometries", type=int, default=1,
                        help="cycle through up to this many fin counts in [2,3)")
    args = parser.parse_args()
    if not 1 <= args.geometries <= COUNT:
        parser.error(f"expected between 1 and {COUNT} geometries")
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        model = args.model.resolve()
        for modes in (1, 2, 8, 32, 128):
            versions = [("current", args.solver.resolve())]
            if args.baseline:
                versions.append(("baseline", args.baseline.resolve()))
            _, _, grouped = run(root,versions[-1][1],model,modes,True,args.geometries)
            elapsed = {name: [] for name,_ in versions}
            memory = {name: 0 for name,_ in versions}
            canonical = None
            for _ in range(5 if args.report else 1):
                for name, solver in versions:
                    dt, rss, result = run(root,solver,model,modes,geometries=args.geometries)
                    elapsed[name].append(dt)
                    memory[name] = max(memory[name], rss)
                    if canonical is not None and canonical != result:
                        raise ValueError(f"nonidentical {name} result at {modes} biases")
                    canonical = result
                    for row, ref in zip(result,grouped):
                        for got, expected in zip(row,ref):
                            if not math.isclose(got,expected,abs_tol=1e-15,rel_tol=1e-12):
                                raise ValueError(f"{modes} biases got {got:.17g}, grouped {expected:.17g}")
                versions.reverse()
            if args.report:
                print(json.dumps(dict(biases=modes, geometries=min(args.geometries, COUNT//modes),
                      seconds=elapsed, peak_KiB=memory,
                      medians={k: statistics.median(v) for k,v in elapsed.items()}, values=canonical)))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as e:
        raise SystemExit(f"CMG replay failed: {e}")
