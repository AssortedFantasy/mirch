"""Linux end-to-end comparison of explicit and synchronized RC decks."""

import argparse
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time


def worker(binary, copies, layout):
    with tempfile.TemporaryDirectory() as tmp:
        deck = Path(tmp) / "case.cir"
        with deck.open("w") as out:
            out.write("Vin rail 0 1\n")
            if layout == "compact":
                out.write(f".parallel {copies} rail\n")
            out.write("Rcell rail common 1Meg\nCcell common 0 1p ic=0\n")
            if layout == "compact":
                out.write(".endparallel\n")
            else:
                for j in range(1, copies):
                    out.write(f"R{j} rail n{j} 1Meg\nC{j} n{j} 0 1p ic=0\n")
            out.write("""Redit rail edited 2Meg
Cedit edited 0 1p ic=0
.tran to=5u init=given
.measure typical v(common) rise=1 level=0.5
.measure edited v(edited) rise=1 level=0.5
.measure rail_current i(Vin) at=1u
""")
        run = subprocess.run([binary, deck], capture_output=True, timeout=60)
        if run.returncode:
            raise SystemExit(run.stderr.decode() or f"Mirch exited {run.returncode}")
        case = json.loads(run.stdout)
        records = case["results"]
        if case["status"] != "ok" or set(records) != {"typical", "edited", "rail_current"}:
            raise SystemExit(f"Incomplete result {case}")
        values = {}
        for name, result in records.items():
            if result["status"] != "ok" or result["unit"] != ("A" if name == "rail_current" else "s"):
                raise SystemExit(f"Invalid {name} result {result}")
            values[name] = result["value"]
        print(json.dumps(dict(layout=layout, copies=copies, results=values,
                              bytes=deck.stat().st_size, stats=case["stats"],
                              solver_peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                              driver_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)))


def trial(binary, copies, layout):
    command = [sys.executable, __file__, binary, "--copies", str(copies), "--worker", layout]
    start = time.perf_counter_ns()
    data = json.loads(subprocess.check_output(command, timeout=90))
    data["elapsed_ns"] = time.perf_counter_ns() - start
    expected = dict(typical=math.log(2)*1e-6, edited=math.log(2)*2e-6,
                    rail_current=-copies*math.exp(-1)/1e6 - math.exp(-.5)/2e6)
    errors = {key: abs(data["results"][key] / exact - 1) for key, exact in expected.items()}
    data["relative_errors"] = errors
    print(json.dumps(data), flush=True)
    if any(not (e <= 1e-12) for e in errors.values()):
        raise SystemExit(f"Relative error above 1e-12 for {layout}, {copies} copies")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--copies", type=int, default=999_999)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--worker", choices=("compact", "explicit"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.copies < 1 or args.repeat < 1:
        parser.error("copies and repeat must be positive")
    if args.worker:
        worker(args.binary.resolve(), args.copies, args.worker)
    else:
        for i in range(args.repeat):
            for form in (("compact", "explicit") if i % 2 else ("explicit", "compact")):
                trial(args.binary.resolve(), args.copies, form)
