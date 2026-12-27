"""Compare native and checked SKY130 sizing loops against independent bindings."""
import json
import math
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time

WIDTHS = (650, 970, 1030, 1500)
NATIVE = """.include process.inc
V1 d 0 1
V2 g 0 1.2
M1 d g 0 0 sky130_fd_pr__nfet_01v8 w=650n l=150n ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1
.op
.measure id i(V1)
"""
CHECKED = """models process from "process.inc"
net d, g
V1 = V(d, 0, 1V)
V2 = V(g, 0, 1.2V)
M1 = MOS(d=d, g=g, s=0, b=0, model=process.sky130_fd_pr__nfet_01v8, w=650nm, l=150nm,
         ad=0[um^2], as=0[um^2], pd=0um, ps=0um, nrd=0, nrs=0, sa=0um, sb=0um, sd=0um, nf=1)
bias = op()
id = bias.i(V1.p)
"""


def worker(exe, cards, fmt, case, cycles):
    start = time.perf_counter_ns()
    Path("process.inc").symlink_to(cards)
    deck = "cell." + fmt
    source = CHECKED if fmt == "mi" else NATIVE
    Path(deck).write_text(source)
    widths = WIDTHS * int(cycles)
    if case == "cold":
        widths = WIDTHS[:1]
    elif case == "topology":
        widths = WIDTHS[:1] * 3
        load = "load = R(d, 0, 10kOhm)" if fmt == "mi" else "Rload d 0 10k"
        Path("loaded." + fmt).write_text(source + load + "\n")
    commands = []
    for i, width in enumerate(widths):
        path = "-" if case == "frozen" and i else deck
        if case == "topology" and i == 1:
            path = "loaded." + fmt
        commands.append(f"{i} {path} M1.w={width}{'nm' if fmt == 'mi' else 'n'}\n")
    flags = [] if case == "fresh" else ["--reuse"]
    raw = subprocess.check_output([exe, "--stream", *flags], input="".join(commands), text=True)
    amps, seconds = [], []
    for i, line in enumerate(raw.splitlines()):
        row = json.loads(line)
        if row["case"] != str(i) or row["status"] != "ok" or row["results"]["id"]["unit"] != "A":
            raise ValueError(f"{fmt} {case} invalid response {row}")
        amps.append(row["results"]["id"]["value"])
        seconds.append(row["stats"]["seconds"])
    work = time.perf_counter_ns() - start
    if len(amps) != len(widths):
        raise ValueError(f"{fmt} {case}: {len(amps)} rows for {len(widths)} requests")
    return dict(amps=amps, seconds=seconds, work_ns=work,
                peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


def launch(exe, cards, fmt, case, cycles):
    import tempfile
    cmd = [sys.executable, "-S", str(Path(__file__).resolve()), "--worker",
           str(exe.resolve()), str(cards.resolve()), fmt, case, str(cycles)]
    with tempfile.TemporaryDirectory() as tmp:
        start = time.perf_counter_ns()
        data = subprocess.check_output(cmd, cwd=tmp, text=True, timeout=120)
        wall = time.perf_counter_ns() - start
    return dict(json.loads(data), wall_ns=wall)


def main():
    import argparse
    import hashlib
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cards", type=Path, help="SKY130 TT process.inc")
    parser.add_argument("engines", type=Path, nargs="+")
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--cycles", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if min(args.runs, args.cycles) < 1:
        parser.error("expected positive runs and cycles")

    def hashes():
        return {str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in [args.cards, *args.engines]}

    with args.output.open("x") as output:
        before = hashes()
        fresh = launch(args.engines[0], args.cards, "cir", "fresh", 1)
        if len(set(fresh["amps"])) != len(WIDTHS):
            raise ValueError("expected distinct currents at all widths")
        print(json.dumps(dict(command=sys.argv, inputs=before, fresh=fresh)), file=output)
        for fmt in ("mi", "cir"):
            for case in ("cold", "frozen", "live", "topology"):
                runs = {exe: [] for exe in args.engines}
                for trial in range(args.runs):
                    for exe in args.engines[::(-1)**trial]:
                        row = launch(exe, args.cards, fmt, case, args.cycles)
                        for i, actual in enumerate(row["amps"]):
                            target = fresh["amps"][i % len(WIDTHS)]
                            if case == "topology":
                                target = fresh["amps"][0] - (1e-4 if i == 1 else 0)
                            if not math.isclose(actual, target, rel_tol=1e-12, abs_tol=1e-16):
                                raise ValueError(f"{exe} {fmt} {case} row {i}: {actual} A vs {target} A")
                        runs[exe].append(row)
                        print(json.dumps(dict(engine=str(exe), fmt=fmt, case=case, trial=trial,
                                              **row)), file=output, flush=True)
                for exe, samples in runs.items():
                    wall = [r["wall_ns"] * 1e-6 for r in samples]
                    later = [s * 1e6 for r in samples for s in r["seconds"][1:]]
                    print(json.dumps(dict(engine=str(exe), fmt=fmt, case=case,
                          wall_ms=statistics.median(wall), range_ms=[min(wall), max(wall)],
                          work_ms=statistics.median(r["work_ns"] for r in samples) * 1e-6,
                          later_us=statistics.median(later) if later else None,
                          peak_kib=max(r["peak_kib"] for r in samples))))
        if before != hashes():
            raise ValueError("input library or simulator changed during the study")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        print(json.dumps(worker(*sys.argv[2:])))
    else:
        main()
