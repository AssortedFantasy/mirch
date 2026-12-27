"""Time a mostly unused checked component library across edits and experiments."""
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import time


def worker(engine, mode, cells, rows):
    library = "".join(f"component Cell{i}(p, n; r={i}kOhm) {{ load = R(p, n, r) }}\n"
                      for i in range(1, cells + 1))
    Path("parts.mi").write_text(library)
    circuit = f"""components kit from "parts.mi"
net bus
drive = V(bus, 0, 1V)
dut = kit.Cell{cells}(p=bus, n=0)
experiment read {{ a = op(); draw = a.i(drive) }}
experiment sense {{
    probe = R(bus, 0, 1MOhm)
    b = op()
    draw = b.i(drive.p)
}}
"""
    Path("base.mi").write_text(circuit)
    if mode == "topology":
        Path("other.mi").write_text(circuit + "shunt = R(bus, 0, 100kOhm)\n")
    requests = []
    for i in range(rows):
        path = "base.mi" if not i or mode == "topology" else "-"
        experiment = "read"
        if i % 2 and mode == "topology":
            path = "other.mi"
        if i % 2 and mode == "experiment":
            experiment = "sense"
        edit = f" dut.r={i}kOhm" if 0 < i < rows - 1 else ""
        requests.append(f"{i} {path} --experiment {experiment}{edit}\n")
    output = subprocess.check_output([engine, "--stream", "--reuse"],
                                     input="".join(requests), text=True, timeout=120)
    amps = []
    for i, line in enumerate(output.splitlines()):
        row = json.loads(line)
        if row["case"] != str(i) or row["status"] != "ok" or row["results"]["draw"]["unit"] != "A":
            raise ValueError(f"{mode} row {i} invalid response {row}")
        amps.append(row["results"]["draw"]["value"])
    if len(amps) != rows:
        raise ValueError(f"{mode} expected {rows} replies, got {len(amps)}")
    return dict(amps=amps, peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


def main():
    import argparse
    import tempfile

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engines", type=Path, nargs="+")
    parser.add_argument("--cells", type=int, default=5000)
    parser.add_argument("--runs", type=int, default=3)
    args = parser.parse_args()
    if min(args.runs, args.cells) < 1:
        parser.error("use positive cell and run counts")
    for mode in ("cold", "sweep", "experiment", "topology"):
        rows = 1 if mode == "cold" else 41
        for trial in range(args.runs):
            for engine in args.engines[::(-1)**trial]:
                cmd = [sys.executable, "-S", Path(__file__).resolve(), "--worker",
                       engine.resolve(), mode, str(args.cells), str(rows)]
                with tempfile.TemporaryDirectory() as directory:
                    start = time.perf_counter_ns()
                    response = subprocess.check_output(cmd, cwd=directory, text=True, timeout=130)
                    wall = time.perf_counter_ns() - start
                row = json.loads(response)
                for i, current in enumerate(row["amps"]):
                    conductance = 1e-3 / (args.cells if i in (0, rows-1) else i)
                    if i % 2:
                        conductance += {"experiment": 1e-6, "topology": 1e-5}.get(mode, 0)
                    if not math.isclose(current, -conductance, rel_tol=1e-12):
                        raise ValueError(f"{engine} {mode} row {i} got {current} A vs {-conductance} A")
                print(json.dumps(dict(engine=str(engine), mode=mode, trial=trial, cells=args.cells,
                                      wall_ns=wall, **row)), flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        print(json.dumps(worker(sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))))
    else:
        main()
