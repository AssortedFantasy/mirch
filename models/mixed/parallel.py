"""Compare two Mirch builds on repeated ASAP7 and SKY130 inverter chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import time


def deck(process, kit, copies, stages):
    if kit == "asap7":
        model = f'.lib "{process}/asap7-corners/process.lib" tt'
        supply, pulse, load = "0.7", "50p 20p 20p 150p 400p", "2f"
        n, p = "nmos_rvt l=21n nfin=3", "pmos_rvt l=21n nfin=3"
        step, stop, sample = "2.0p", "400.0p", "200.0p"
    else:
        model = f'.include "{process}/sky130/process.inc"'
        supply, pulse, load = "1.8", "0.1n 0.05n 0.05n 0.4n 1n", "5f"
        layout = "nf=1 ad=0 as=0 pd=0 ps=0 sa=0 sb=0 sd=0 nrd=0 nrs=0"
        n = f"sky130_fd_pr__nfet_01v8 l=150n w=650n {layout}"
        p = f"sky130_fd_pr__pfet_01v8 l=150n w=1u {layout}"
        step, stop, sample = "10.0p", "1.0n", "0.5n"
    rows = [f"* {kit} {copies}x{stages} inverter array", model, f"Vdd vdd 0 {supply}",
            f"Vin in0 0 PULSE(0 {supply} {pulse})"]
    for i in range(copies):
        gate = "in0"
        for j in range(stages):
            key = f"{i}_{j}"
            rows += [f"Mpd_{key} n_{key} {gate} 0 0 {n}",
                     f"Mpu_{key} n_{key} {gate} vdd vdd {p}", f"Cl_{key} n_{key} 0 {load}"]
            gate = f"n_{key}"
    rows += [f".tran {step} {stop} 0 {step}",
             f".meas tran vout find v(n_0_{stages-1}) at={sample}", ".end", ""]
    return "\n".join(rows).encode()


def trial(binary, process, kit, copies, stages, workers, generic=False):
    cmd = [binary, "--legacy"]
    if generic:
        cmd.append("--generic")
    if kit == "asap7":
        cmd += ["--osdi", process / "asap7-corners/process.osdi"]

    def solve(_):
        row = json.loads(subprocess.check_output([*cmd, "-"], input=data, timeout=180))
        result = row["results"]["vout"]
        if (row["solve"], row["status"], result["status"], result["unit"]) != ("ok", "ok", "ok", "V"):
            raise ValueError(f"{binary} invalid result {row}")
        stats = row["stats"]
        return stats["steps"], result["value"], stats["unknowns"], stats["original_unknowns"]

    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    data = deck(process, kit, copies, stages)
    with ThreadPoolExecutor(workers) as pool:
        answers = set(pool.map(solve, range(workers)))
    wall = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if len(answers) != 1:
        raise ValueError(f"{binary} inconsistent concurrent results {answers}")
    (steps, vout, unknowns, original), = answers
    return dict(wall_s=wall, user_s=after.ru_utime-before.ru_utime,
                sys_s=after.ru_stime-before.ru_stime, steps=steps, vout_V=vout,
                unknowns=unknowns, original_unknowns=original, generic=generic)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--process", type=Path, default=Path("out/process"))
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--generic", action="store_true", help="Time full arrays without structural reductions")
    args = parser.parse_args()
    if args.workers < 1 or args.repeat < 1:
        parser.error("Expected positive worker and repeat counts")
    builds = [args.baseline.resolve(), args.candidate.resolve()]
    for kit, copies, stages in [("asap7", 16, 8), ("sky130", 12, 8),
                                ("asap7", 32, 8), ("sky130", 25, 12)]:
        devices = 2 * copies * stages
        expected = {}
        for rep in range(args.repeat):
            for count in sorted({1, args.workers}):
                for binary in builds if rep % 2 == 0 else reversed(builds):
                    row = trial(binary, args.process.resolve(), kit, copies, stages, count, args.generic)
                    result = row["steps"], row["vout_V"]
                    if expected.setdefault(binary, result) != result:
                        raise ValueError(f"{binary} {kit} {devices} changed {expected[binary]} to {result}")
                    reference = expected[builds[0]][1]
                    if not math.isclose(result[1], reference, rel_tol=0, abs_tol=1e-6):
                        raise ValueError(f"{kit} {devices} Vout differs by more than 1 µV: {reference}, {result[1]}")
                    print(json.dumps(dict(kit=kit, devices=devices, binary=str(binary), workers=count,
                                          repeat=rep+1, MIRCH_THREADS=os.getenv("MIRCH_THREADS"), **row)),
                          flush=True)


if __name__ == "__main__":
    main()
