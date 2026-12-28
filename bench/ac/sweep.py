"""Time complete AC scripts. Pass --output FILE to retain every point."""
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import time

AMPLIFIER = Path(__file__).with_name("amplifier.cir")
SCENARIOS = ("cold", "sweep", "topology")


def run(exe, kind, case):
    start = time.perf_counter_ns()
    deck = AMPLIFIER.read_text()
    points = [10**(i/50) for i in range(1 if case == "cold" else 451)]
    # Add a package and return to the original circuit, in one Mirch process.
    variants = [deck]
    if case == "topology":
        extra = "Rbond out pad 12\nCpad pad 0 4p\n"
        variants += [deck.replace(".ac freq", extra + ".ac freq"), deck]
    results, newton, reused = [], [], 0
    if kind == "ngspice":
        for circuit in variants:
            body = circuit.partition(".ac freq")[0]
            grid = "lin 1 1 1" if case == "cold" else "dec 50 1 1G"
            Path("amp.cir").write_text(body + f""".options reltol=1e-10 abstol=1e-15 vntol=1e-12
.ac {grid}
.control
set numdgt=17
set wr_singlescale
run
wrdata response.txt mag(v(out)) ph(v(out))
quit
.endc
.end
""")
            subprocess.run([exe, "-n", "-b", "amp.cir"], check=True, stdout=subprocess.DEVNULL)
            response = Path("response.txt")
            for line in response.read_text().splitlines():
                f, gain, phase = map(float, line.split())
                results.append((f, gain, math.degrees(phase)))
            response.unlink()
    else:
        reuse = kind != "fresh"
        commands = []
        for i, circuit in enumerate(variants):
            path = f"amp{i}.cir"
            if kind == "grid":
                grid = "lin 1 1 1" if case == "cold" else "dec 50 1 1G"
                Path(path).write_text(circuit.replace(".ac freq={f}", ".ac " + grid))
                commands.append(f"{i} {path}\n")
                continue
            Path(path).write_text(circuit)
            for j, hz in enumerate(points):
                source = path if not reuse or j == 0 else "-"
                commands.append(f"{len(commands)} {source} f={hz:.17g}\n")
        argv = [exe, "--stream"] + (["--reuse"] if reuse else [])
        raw = subprocess.check_output(argv, input="".join(commands), text=True)
        for i, line in enumerate(raw.splitlines()):
            row = json.loads(line)
            if row["case"] != str(i) or row["status"] != "ok":
                raise ValueError(f"bad response at {i}: {row}")
            if kind == "grid":
                samples = row["sweep"]["points"]
                if row["stats"]["linearizations"] != 1 or len(samples) != len(points):
                    raise ValueError(f"bad grid length or linearization count at {i}")
                reused += len(samples)-1
            else:
                samples = [dict(value=points[i % len(points)], results=row["results"],
                                newton=row["stats"]["newton"])]
                reused += row["stats"]["elaboration"] == "frequency"
            for point in samples:
                gain, phase = (point["results"][k] for k in ("gain", "phase"))
                if gain["unit"] != "V" or phase["unit"] != "deg":
                    raise ValueError(f"wrong unit at {i}: {point}")
                results.append((point["value"], gain["value"], phase["value"]))
                newton.append(point["newton"])
    elapsed = time.perf_counter_ns() - start
    if len(results) != len(variants) * len(points):
        raise ValueError(f"{kind} returned {len(results)} points")
    return dict(points=results, newton=newton, reused=reused, work_ns=elapsed,
                peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


def score(row, reference):
    err_v = err_deg = 0
    for i, ((freq, v, p), (hz, gain, phase)) in enumerate(zip(row["points"], reference, strict=True)):
        delta_v = abs(v - gain)
        delta_deg = abs(math.remainder(p - phase, 360))
        if not (math.isclose(freq, hz, rel_tol=1e-12) and delta_v < 1e-7 and delta_deg < 1e-5):
            raise ValueError(f"point {i} got {freq, v, p} expected {hz, gain, phase}")
        err_v = max(err_v, delta_v)
        err_deg = max(err_deg, delta_deg)
    return dict(max_v=err_v, max_deg=err_deg)


def main():
    import argparse
    import hashlib
    import statistics
    import tempfile

    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from bench.refpaths import ngspice_executable

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch-models"))
    parser.add_argument("--ngspice", type=Path, help="override the ngspice 47 executable")
    parser.add_argument("--baseline", type=Path, help="also test an earlier --reuse binary")
    parser.add_argument("--runs", type=int, default=7)
    parser.add_argument("--output", type=Path, help="new JSONL file")
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    engines = dict(ngspice=ngspice_executable(parser, args.ngspice), fresh=args.mirch, reuse=args.mirch, grid=args.mirch)
    if args.baseline:
        engines["baseline"] = args.baseline
    hashes = {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in engines.items()}
    records = args.output.open("x") if args.output else None
    for case in SCENARIOS:
        runs = {k: [] for k in engines}
        for trial in range(args.runs):
            for kind in (engines if trial % 2 == 0 else reversed(engines)):
                cmd = [sys.executable, "-S", str(Path(__file__).resolve()), "--worker",
                       str(engines[kind].resolve()), kind, case]
                with tempfile.TemporaryDirectory() as temp:
                    start = time.perf_counter_ns()
                    out = subprocess.check_output(cmd, text=True, cwd=temp, timeout=15)
                    wall = time.perf_counter_ns() - start
                row = dict(**json.loads(out), kind=kind, case=case, trial=trial, wall_ns=wall,
                           sha256=hashes[kind])
                if records:
                    print(json.dumps(row), file=records, flush=True)
                runs[kind].append(row)
        reference = runs["ngspice"][0]["points"]
        for kind, rows in runs.items():
            errors = [score(r, reference) for r in rows]
            for row in rows:
                if kind in ("reuse", "grid"):
                    expected = 0 if case == "cold" else 450 * (3 if case == "topology" else 1)
                    if row["reused"] != expected or sum(n == 0 for n in row["newton"]) != expected:
                        raise ValueError(f"wrong reuse count for {case}: expected {expected}")
                if case == "topology":
                    samples = row["points"]
                    if not abs(samples[350][1] - samples[801][1]) > .01:
                        raise ValueError("load edit did not change gain at 10 MHz")
                    if samples[:451] != samples[902:]:
                        raise ValueError(f"{kind} undo did not restore the original sweep")
            wall = [r["wall_ns"] / 1e6 for r in rows]
            print(json.dumps(dict(kind=kind, case=case, count=len(reference),
                  newton=sum(rows[0]["newton"]) if rows[0]["newton"] else None,
                  peak_kib=max(r["peak_kib"] for r in rows),
                  wall_ms=statistics.median(wall), wall_range_ms=[min(wall), max(wall)],
                  work_ms=statistics.median(r["work_ns"] for r in rows) / 1e6,
                  **{k: max(e[k] for e in errors) for k in errors[0]})))
    if records:
        records.close()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        print(json.dumps(run(*sys.argv[2:])))
    else:
        main()
