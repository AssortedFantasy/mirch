"""Time fresh scripts on a bank of two-stage CMOS chains. Save every run as JSON."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import resource
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter_ns

from check import chains

names = ("rise", "fall", "high", "last", "supply")


def rk4(count, dense, per_ps):
    # Independent unloaded gate model. Time in ps, current in mA, charge in fC.
    # In the sparse case the other chains stay exactly at (1.8,0) V.
    def ids(g, d):
        v = max(g - .45, 0.)
        z = min(d, v)
        return (0.2/.18) * (v - z/2) * z * (1 + .04*d)

    def derivative(t, x, y):
        gate = 1.8 * max(0., min(1., (t-1000)/100, (2200-t)/100))
        p, q = ids(1.8-gate, 1.8-x), ids(1.8-x, 1.8-y)
        return (p-ids(gate, x))/20, (q-ids(x, y))/20, -(p+q)

    x, y, charge = 1.8, 0., 0.
    h = 1/per_ps
    events = []
    for i in range(3000 * per_ps):
        t = i/per_ps
        a, b, c = derivative(t, x, y)
        d, e, f = derivative(t+h/2, x+a*h/2, y+b*h/2)
        g, j, k = derivative(t+h/2, x+d*h/2, y+e*h/2)
        l, m, n = derivative(t+h, x+g*h, y+j*h)
        x += h*(a+2*d+2*g+l)/6
        old = y
        y += h*(b+2*e+2*j+m)/6
        charge += h*(c+2*f+2*k+n)/6
        if (y >= .9) != (old >= .9):
            events.append((t+h*(.9-old)/(y-old)) * 1e-12)
        if i+1 == 1800 * per_ps:
            high = y
    assert len(events) == 2
    return dict(rise=events[0], fall=events[1], high=high, last=high if dense else 0.,
                supply=charge * 1e-15 * (count if dense else 1))


def deck(engine, count, dense, step, tol, atol):
    body = chains(count, dense, engine == "replicas")
    if engine in ("generic", "fold", "replicas"):
        return body.replace("maxstep=10p", f"maxstep={step}p").replace("rtol=0.0001", f"rtol={tol} atol={atol}")
    ng = engine == "ngspice"
    options = (f".option klu gmin=1e-20 reltol={tol}" if ng else
               f".options timeint reltol={tol}\n.options device gmin=1e-20")
    devs = body.split(".tran")[0].replace("lambda=0.04)", "lambda=0.04 is=1e-30)")
    active, last = f"x{count//2}_1", f"x{count-1}_1"
    save = f".save v({active}) v({last}) i(vdd)\n" if ng else ""
    # Xyce treats a sample within MINVAL seconds as a hit at AT. A picosecond
    # default can select the previous point, particularly on rapid edges.
    at = "at=1.8n" if ng else "at=1.8n minval=1e-21"
    return f"""Bank of two-stage inverters
{options}
{devs}{save}.tran {step}p 3n 0 {step}p
.measure tran mrise when v({active})=0.9 rise=1
.measure tran mfall when v({active})=0.9 fall=1
.measure tran mhigh find v({active}) {at}
.measure tran mlast find v({last}) {at}
.measure tran msupply integ i(VDD) from=0 to=3n
.end
"""


def worker(engine, exe, count, activity, step, tol, atol):
    data = deck(engine, int(count), activity == "all", step, tol, atol)
    options = {"ngspice": ["-n", "-b"], "xyce": [], "fold": ["--fold"], "generic": ["--generic"], "replicas": ["--generic"]}
    command = [exe, *options[engine], "bank.cir"]
    with tempfile.TemporaryDirectory() as path:
        (Path(path) / "bank.cir").write_text(data)
        process = subprocess.run(command, capture_output=True, text=True, cwd=path, timeout=120)
    text = process.stdout
    if process.returncode or "Error" in process.stderr:
        sys.exit(process.stderr[-600:] + text[-600:])
    if engine in ("fold", "generic", "replicas"):
        result = json.loads(text)
        if result["status"] != "ok" or result["solve"] != "ok":
            sys.exit(f"Incomplete case {result}")
        for key, unit in zip(names, ("s", "s", "V", "V", "C")):
            item = result["results"][key]
            if item["status"] != "ok" or item["unit"] != unit:
                sys.exit(f"Invalid measurement {key} {item}")
        values = {k: item["value"] for k, item in result["results"].items()}
        stats = result["stats"]
    else:
        if engine == "ngspice" and "Using KLU" not in text:
            sys.exit("ngspice KLU required")
        pairs = re.findall(r"^m(rise|fall|high|last|supply)\s*=\s*(\S+)", text.lower(), re.M)
        if len(pairs) != len(names):
            sys.exit(f"Wrong measurement count {pairs}")
        values = {k: float(v) for k, v in pairs}
        stats = {}
    if set(values) != set(names) or not all(map(math.isfinite, values.values())):
        sys.exit(f"Invalid response {values} {text[-500:]}")
    print(json.dumps(dict(values=values, command=command, stats=stats,
                          sha256=hashlib.sha256(data.encode()).hexdigest(),
                          driver_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


def rank(grid, rows, repeat):
    """Keep all misses, and rank only complete, passing settings for each engine."""
    summaries = []
    winners = {engine: None for engine, _ in grid}
    for engine, setting in grid:
        group = [r for r in rows if (r["engine"], r["setting"]) == (engine, setting)]
        issues = []
        worst = 0.
        if sorted(r["repeat"] for r in group) != list(range(repeat)):
            issues.append("missing or duplicate repetition")
        for r in group:
            if "failure" in r:
                issues.append(f"repeat {r['repeat']} failed {r['failure']}")
                continue
            if set(r.get("errors", {})) != set(names):
                issues.append(f"repeat {r['repeat']} incomplete measurements")
                continue
            for name, ratio in r["errors"].items():
                if not (math.isfinite(ratio) and 0 <= ratio <= 1):
                    issues.append(f"repeat {r['repeat']} {name} used {ratio:.5g} of budget")
                worst = max(worst, ratio)
        entry = dict(engine=engine, setting=setting, passed=not issues, issues=issues)
        summaries.append(entry)
        if issues:
            continue
        times = [r["ns"]/1e6 for r in group]
        entry.update(worst=worst, median_ms=median(times), min_ms=min(times),
                     max_ms=max(times), peak_kib=max(r["child_kib"] for r in group))
        best = winners[engine]
        if best is None or entry["median_ms"] < best["median_ms"]:
            winners[engine] = entry
    return summaries, winners


def report(output, grid, repeat):
    summaries, winners = rank(grid, output["runs"], repeat)
    output.update(settings=summaries, best=winners)
    for entry in summaries:
        if not entry["passed"]:
            print(f"{entry['engine']} {entry['setting']} excluded, {entry['issues'][0]}",
                  file=sys.stderr)
    for engine, best in winners.items():
        if best is None:
            print(f"{engine} has no passing setting", file=sys.stderr)
        else:
            print(f"{engine:8} {best['setting']} worst={best['worst']:.4g} "
                  f"{best['median_ms']:.3f} ms [{best['min_ms']:.3f},{best['max_ms']:.3f}] "
                  f"{best['peak_kib']} KiB")
    return int(any(best is None for best in winners.values()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    p.add_argument("--refs", type=Path)
    p.add_argument("--revision", help="revision used to build the Mirch binary")
    p.add_argument("--count", type=int, default=256)
    p.add_argument("--repeat", type=int, default=3)
    p.add_argument("--activity", choices=["one", "all"], default="one")
    p.add_argument("--atol", default="1e-8", help="Mirch absolute voltage tolerance")
    p.add_argument("--report", type=Path, required=True)
    p.add_argument("--engines", nargs="+", default=["fold", "generic", "ngspice", "xyce"])
    p.add_argument("--settings", nargs="+", default=["10,1e-4"], help="pairs maxstep_ps,rtol")
    args = p.parse_args()
    if args.count < 3 or args.repeat < 1:
        p.error("count must be at least 3 and repeat at least 1")
    paths = {"fold": args.mirch, "generic": args.mirch, "replicas": args.mirch}
    if args.refs:
        paths.update(ngspice=args.refs / "ngspice-47", xyce=args.refs / "Xyce-7.10.0")
    if not set(args.engines).issubset(paths):
        p.error("specify --refs path/to/bin or limit --engines to fold generic")
    if len(set(args.engines)) != len(args.engines) or len(set(args.settings)) != len(args.settings):
        p.error("duplicate engine or setting")
    dense = args.activity == "all"
    reference = rk4(args.count, dense, 20)
    coarse = rk4(args.count, dense, 10)
    budget = dict(rise=1e-12, fall=1e-12, high=1e-3, last=1e-3,
                  supply=.01*abs(reference["supply"]))
    def error(row):
        return {k: abs(row[k]-reference[k])/budget[k] for k in names}
    if not max(error(coarse).values()) < .001:
        sys.exit("RK4 reference refinement exceeded 0.001 of the error budget")
    revision = args.revision or subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    rows = []
    output = dict(reference=reference, coarse=coarse, budget=budget, runs=rows,
                  activity=args.activity, count=args.count, revision=revision,
                  argv=sys.argv, binary_hashes={
                      e: hashlib.sha256(paths[e].read_bytes()).hexdigest() for e in args.engines})
    grid = [(e, s) for s in args.settings for e in args.engines]
    for i in range(args.repeat):
        for engine, setting in grid[i:] + grid[:i]:
            row = dict(engine=engine, setting=setting, repeat=i)
            cmd = [sys.executable, "-S", __file__, "worker", engine, paths[engine].resolve(),
                   str(args.count), args.activity, *setting.split(","), args.atol]
            start = perf_counter_ns()
            child = subprocess.run(cmd, text=True, capture_output=True,
                                   env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
            row["ns"] = perf_counter_ns() - start
            if child.returncode:
                row.update(failure=child.stderr[-700:])
            else:
                row.update(json.loads(child.stdout))
                row["errors"] = error(row["values"])
                row["score"] = max(row["errors"].values())
            rows.append(row)
            args.report.write_text(json.dumps(output, indent=2) + "\n")
    status = report(output, grid, args.repeat)
    args.report.write_text(json.dumps(output, indent=2) + "\n")
    return status


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        worker(*sys.argv[2:])
    else:
        sys.exit(main())
