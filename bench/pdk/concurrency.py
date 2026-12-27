"""Trade first-answer latency for throughput on four SKY130 write experiments."""

import argparse
import concurrent.futures
import json
import os
import platform
import resource
import statistics
import sys
import time
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from connected import compare, execute, quantities, reference, unit
from networks import DESIGNS
from sky130 import PDK, require

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from mirch import study


ARRAYS = ("array8x4", "array16x12")
LOADS = (1, 3, 5, 7)


def native(net, pdk):
    return net.native(pdk, 25, .01, .0005)


def controls(name, pdk, mirch, ngspice):
    """A fresh process with literal component values for every edit."""
    result = {}
    for load in LOADS:
        net = DESIGNS[name](pdk)
        i, = [i for i, line in enumerate(net.lines) if line.split()[0] == "Cfa_0_0"]
        net.lines[i] = f"{net.lines[i].rsplit(' ', 1)[0]} {load}f"
        fresh = execute(net, native(net, pdk), mirch, False)
        runs, drift = reference(net, pdk, ngspice, None)
        errors = compare(net, fresh["values"], runs[-1]["values"])
        require(all(v["fraction"] <= 1 for v in errors.values()), str(errors))
        result[load] = dict(fresh=fresh, errors=errors, drift=drift,
                            reference=runs, quantities=quantities(net, fresh["values"]))
        print(name, load, result[load]["quantities"], errors, flush=True)
    delays = [r["quantities"]["write_delay_s"] for r in result.values()]
    require(len(set(delays)) == len(delays), "edits did not change write delay")
    return result


def cpu(who):
    usage = resource.getrusage(who)
    return usage.ru_utime + usage.ru_stime


def trial(args, cpus, name, active, refs):
    """Include PDK loading, generation, all workers and result validation."""
    host = cpu(resource.RUSAGE_SELF)
    child = cpu(resource.RUSAGE_CHILDREN)
    t0 = time.perf_counter()
    pdk = PDK(args.cache)
    net = DESIGNS[name](pdk)
    source = native(net, pdk)

    def lane(index):
        # On Linux pid 0 here identifies only the calling thread. The
        # spawned solver inherits its subset of the same four logical CPUs.
        subset = cpus[index::active]
        os.sched_setaffinity(0, subset)
        require(os.sched_getaffinity(0) == set(subset), "CPU affinity changed")
        points = []
        with study(deck, mirch=args.mirch) as base:
            for load in LOADS[index::active]:
                answer = base.edit("Cfa_0_0.c", f"{load}f").ask()
                require(answer.complete, "incomplete measurements")
                expected = refs[load]["fresh"]["values"]
                require(expected.keys() == answer.row["results"].keys(), "probe set changed")
                for key, (_, action) in net.probes.items():
                    value = answer.value(key, unit(action))
                    require(value == expected[key],
                            f"{name} {load} fF {key}: {value} vs {expected[key]}")
                points.append(dict(load_ff=load, cpus=subset, ready_s=time.perf_counter() - t0))
        return points

    with TemporaryDirectory() as directory:
        deck = Path(directory) / "write.cir"
        deck.write_text(source)
        with concurrent.futures.ThreadPoolExecutor(max_workers=active) as pool:
            points = [point for group in pool.map(lane, range(active)) for point in group]
    wall = time.perf_counter() - t0
    return dict(active=active, first_s=min(p["ready_s"] for p in points), wall_s=wall,
                writes_per_s=len(points) / wall, points=points,
                simulator_cpu_s=cpu(resource.RUSAGE_CHILDREN) - child,
                host_cpu_s=cpu(resource.RUSAGE_SELF) - host,
                deck_sha256=sha256(source.encode()).hexdigest())


def experiment(args, cpus, name, refs):
    rows = []
    for repeat in range(args.repeat):
        for active in ((1, 2, 4), (4, 1, 2), (2, 4, 1))[repeat % 3]:
            row = trial(args, cpus, name, active, refs)
            rows.append(row)
            print(name, repeat, active, row["first_s"], row["wall_s"],
                  row["simulator_cpu_s"], flush=True)
    require(len({r["deck_sha256"] for r in rows}) == 1, "timed deck changed")
    for active in (1, 2, 4):
        group = [r for r in rows if r["active"] == active]
        print(name, active, "medians", {
            key: statistics.median(r[key] for r in group)
            for key in ("first_s", "wall_s", "writes_per_s", "simulator_cpu_s", "host_cpu_s")
        }, flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--mirch", type=Path, required=True)
    parser.add_argument("--ngspice", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()
    cpus = sorted(os.sched_getaffinity(0))
    if len(cpus) != 4 or args.repeat < 1:
        parser.error("Use taskset to select four CPUs and a positive --repeat")
    os.environ.update(OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1",
                      OPENBLAS_NUM_THREADS="1", LC_ALL="C")

    def hashes():
        return {key: sha256(path.read_bytes()).hexdigest()
                for key, path in [("mirch", args.mirch), ("ngspice", args.ngspice)]}

    pdk = PDK(args.cache)
    result = dict(builds=hashes(), cpus=cpus, cases={}, python=platform.python_version(),
                  machine=platform.machine(), kernel=platform.release())
    for name in ARRAYS:
        refs = controls(name, pdk, args.mirch.resolve(), args.ngspice.resolve())
        rows = experiment(args, cpus, name, refs)
        result["cases"][name] = dict(controls=refs, trials=rows)
    require(result["builds"] == hashes(), "solver binary changed")
    args.report.write_text(json.dumps(result, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
