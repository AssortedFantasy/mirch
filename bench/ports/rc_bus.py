"""Sweep all directions on the RC bus and check against cosine modes."""
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.ac.bus import circuit


def reference(n, lanes, hz, bridge):
    # Drive one transverse mode at a time. Start at unit voltage on the
    # unloaded far end and sum currents back towards the 50 ohm sources.
    modes = []
    for k in range(lanes):
        theta = k*math.pi/lanes
        y = 1j*math.tau*hz*(2-math.cos(theta))*1e-9/n
        v, i = 1, 0
        for j in range(n, 0, -1):
            i += v*y
            if bridge and j == n//3 and k % 2:
                i += 2*v/330
            v += (1000/n)*i
        # Reverse odd terminals on the way in and on the way out.
        b = [(-1)**j * math.sqrt((2 if k else 1)/lanes) * math.cos((j+.5)*theta)
             for j in range(lanes)]
        modes.append((b, (v-50*i)/(v+50*i)))
    return [[sum(b[i]*b[j]*s for b,s in modes) for j in range(lanes)] for i in range(lanes)]


def run(exe, n, lanes, count, bridge, start):
    devices = circuit(n, lanes, bridge).splitlines()[lanes:]
    path = Path("bus.cir")
    path.write_text("\n".join(devices) + f"\n.ac freq={start}\n")
    cmd = [exe, "ports", path]
    for k in range(lanes):
        cmd += ["--port", f"0,t{k}_0,50" if k%2 else f"t{k}_0,0,50"]
    if count > 1:
        cmd += ["--band", str(start), str(100*start), str(count)]
    row = json.loads(subprocess.check_output(cmd, text=True))
    if row["solve"] != "ok" or len(row["ports"]) != lanes or len(row["points"]) != count:
        raise ValueError(row)
    return dict(points=row["points"], stats=row["stats"],
                peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


def score(n, lanes, count, bridge, points, start=1000000):
    worst = 0.
    for k, point in enumerate(points):
        hz = start * 10**(2*k/max(1,count-1))
        if not math.isclose(point["hz"], hz, rel_tol=1e-13):
            raise ValueError(f"frequency {k}, got {point['hz']} expected {hz}")
        exact = reference(n, lanes, hz, bridge)
        for i, (row, ref) in enumerate(zip(point["s"], exact, strict=True)):
            for j, (pair, truth) in enumerate(zip(row, ref, strict=True)):
                err = abs(complex(*pair)-truth)
                if not err < 1e-9:
                    raise ValueError(f"point {k} S[{i},{j}] complex error {err}")
                worst = max(worst,err)
    return worst


def main():
    import argparse
    import statistics
    import tempfile

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--sections", type=int, default=256)
    parser.add_argument("--lanes", type=int, default=8)
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--count", type=int, default=21)
    parser.add_argument("--start", type=int, default=1000000, help="first frequency in Hz")
    args = parser.parse_args()
    n, m = args.sections, args.lanes
    if min(args.start,args.count,args.runs) < 1 or n < 3 or m < 2:
        parser.error("need positive count and runs, >=3 sections and >=2 lanes")
    engines = {"mirch": args.mirch.resolve()}
    if args.baseline:
        engines["baseline"] = args.baseline.resolve()
    for count, bridge in [(1, 0), (args.count, 0), (args.count, 1)]:
        trials = {k: [] for k in engines}
        for j in range(args.runs):
            for name in (engines if j%2 == 0 else reversed(engines)):
                argv = [sys.executable, "-S", str(Path(__file__).resolve()), "--worker",
                        engines[name], str(n), str(m), str(count), str(bridge), str(args.start)]
                with tempfile.TemporaryDirectory() as tmp:
                    t0 = time.perf_counter_ns()
                    raw = subprocess.check_output(argv, cwd=tmp, timeout=180)
                    ms = (time.perf_counter_ns()-t0)/1e6
                row = json.loads(raw)
                error = score(n,m,count,bridge,row["points"],args.start)
                trials[name].append((ms,row["peak_kib"],error,row["stats"]))
        for name, rows in trials.items():
            times, rss, errors, stats = zip(*rows)
            print(json.dumps(dict(solver=name, count=count, bridge=bridge, start=args.start,
                  median_ms=statistics.median(times), range_ms=[min(times),max(times)],
                  peak_kib=max(rss), worst=max(errors), stats=stats[0])),flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        print(json.dumps(run(sys.argv[2], *map(int,sys.argv[3:]))))
    else:
        main()
