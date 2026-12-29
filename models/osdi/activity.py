"""Compare complete CMG solves with the same transistor count and different activity."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from models.osdi.plan import chain


def deck(case, stages):
    if case == "active":
        return chain(stages)
    rows = chain(8).splitlines()
    result = [row for row in rows if row.startswith(("V", ".model"))]
    for i in range(stages // 8):
        for row in rows:
            if not row.startswith(("M", "Cl")):
                continue
            name, pins = row.split(" ", 1)
            pins = re.sub(r"\bn([1-8])\b", rf"n\1_{i}", pins)
            if case == "quiet" and i:
                pins = pins.replace(" n0 ", " 0 ")
            if case == "mismatch":
                pins = pins.replace(" 2f", f" {2 + i / 1000}f")
            result.append(f"{name}_{i} {pins}")
    result.extend(row.replace("n2)", "n2_0)") for row in rows
                  if row.startswith((".tran", ".measure supply", ".measure first", ".end")))
    return "\n".join(result) + "\n"


def trial(solver, model, case, stages, clients):
    def solve(_):
        cmd = [solver, "--osdi", model, "-"]
        result = json.loads(subprocess.check_output(cmd, input=text, text=True, timeout=120))
        if result["status"] != "ok":
            raise ValueError(f"{case} incomplete {result}")
        for key in ("seconds", "simulated_per_second"):
            result["stats"].pop(key, None)
        return result

    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.perf_counter()
    text = deck(case, stages)
    with ThreadPoolExecutor(clients) as pool:
        answers = list(pool.map(solve, range(clients)))
    wall = time.perf_counter() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
    if any(answer != answers[0] for answer in answers):
        raise ValueError(f"{solver} inconsistent answers for {case}")
    return answers[0], wall, cpu


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--stages", type=int, default=96)
    parser.add_argument("--clients", type=int, default=1)
    args = parser.parse_args()
    if min(args.repeat, args.stages, args.clients) < 1 or args.stages % 8:
        parser.error("Expected positive counts and a multiple of eight stages")
    for case in ("active", "copies", "quiet", "mismatch"):
        reference = None
        for rep in range(args.repeat):
            builds = {"baseline": args.baseline, "candidate": args.candidate}
            for build in builds if rep % 2 == 0 else reversed(builds):
                answer, wall, cpu = trial(builds[build], args.model, case, args.stages, args.clients)
                if reference is not None and reference != answer:
                    raise ValueError(f"{build} changed the {case} answer or solver decisions")
                reference = answer
                print(json.dumps(dict(case=case, build=build, repeat=rep+1, clients=args.clients,
                                      stages=args.stages, MIRCH_THREADS=os.getenv("MIRCH_THREADS"),
                                      wall_s=wall, cpu_s=cpu, steps=answer["stats"]["steps"],
                                      crossing_s=answer["results"]["first"]["value"],
                                      charge_C=answer["results"]["supply"]["value"])), flush=True)


if __name__ == "__main__":
    main()
