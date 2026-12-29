"""Lossless transmission-line splices against one forward and one return wave."""
import argparse
import collections
import concurrent.futures
import itertools
import json
import math
from pathlib import Path
import subprocess
import time


def deck(count, z, load, rail, reverse, amplitude, rise):
    ref = "ref" if rail else "0"
    lines = [f"Vbias ref 0 {rail}"] if rail else []
    lines += [f"Vdrive d {ref} pwl(0 0 50p 0 {50+rise}p {amplitude})", f"Rs d n0 {z}"]
    delays = [31.17 + i*4.2615 for i in range(count)]
    for i, delay in enumerate(delays):
        ports = f"{ref} n{i} {ref} n{i+1}" if reverse and i%2 else f"n{i} {ref} n{i+1} {ref}"
        lines.append(f"T{i} {ports} z0={z} td={delay}p")
    far = amplitude*load/(z+load)
    lines += [f"Rload n{count} {ref} {load}", ".tran to=20n maxsteps=12000",
              f".measure first v(n{count},{ref}) rise=1 level={far/2}",
              f".measure far v(n{count},{ref}) at=19n",
              f".measure back v(n0,{ref}) at=9n",
              ".measure supply i(Vdrive) at=17n"]
    expected = dict(first=(50 + rise/2 + math.fsum(delays))*1e-12, far=far, back=far,
                    supply=-amplitude/(load+z))
    # At each splice, sample after the launch has arrived and before
    # the return can get there. The shortest section takes over 30 ps.
    for i in range(count):
        t = math.fsum(delays[:i]) + 50+rise+10
        lines.append(f".measure tap{i} v(n{i},{ref}) at={t}p")
        expected[f"tap{i}"] = amplitude/2
    return "\n".join(lines)+"\n", expected


def run(mirch, params):
    source, oracle = deck(*params)
    start = time.perf_counter()
    proc = subprocess.run([mirch, "-"], input=source, capture_output=True, text=True, timeout=20)
    elapsed = time.perf_counter() - start
    data = json.loads(proc.stdout)
    row = dict(parameters=params, seconds=elapsed, status=data["status"])
    if proc.returncode or data["status"] != "ok":
        row.update(error=data.get("error"))
        return row
    row["steps"] = data["stats"]["steps"]
    row["errors"] = {k: abs(data["results"][k]["value"] - v) for k,v in oracle.items()}
    for k, error in row["errors"].items():
        if error > (1e-20 if k == "first" else 1e-11):
            row["status"] = "wrong"
            break
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    variants = itertools.product([2,4,8,16], [40, 42.3, 47.5, 50, 53.2, 60, 72.013, 75, 91, 100],
                                 [.5, 1, 1.03, 2], [0, .6, 12], [False, True], [(1, 20), (.8, 28.2), (1.2, 35)])
    cases = [(n, z, z*ratio, b, r, a, edge) for n, z, ratio, b, r, (a, edge) in variants]
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        rows = list(pool.map(lambda p: run(args.mirch.resolve(),p), cases))
    if args.out:
        args.out.write_text(json.dumps(rows, indent=2, allow_nan=False)+"\n")
    print(collections.Counter((r.get("error") or {}).get("code",r["status"]) for r in rows))
    failures = [r for r in rows if r["status"] != "ok"]
    if failures:
        print(failures[0])
        raise SystemExit(1)


if __name__ == "__main__":
    main()
