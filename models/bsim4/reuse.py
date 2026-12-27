"""Check exact model sharing and optionally compare binaries on repeated devices."""

import argparse
import json
from pathlib import Path
import statistics
import subprocess
import tempfile
import time


def simulate(engine, deck):
    proc = subprocess.run([engine, deck], text=True, capture_output=True, timeout=30)
    if proc.returncode:
        raise ValueError(f"{engine} {deck} returned {proc.returncode} {proc.stderr}")
    return {k: v["value"] for k, v in json.loads(proc.stdout)["results"].items()}


def check(engine, deck):
    # Repeat geometries and biases across nonconsecutive devices.
    # Mutate each model input in isolation, including absent parameters.
    controls = [(1, 180, "n", "vth0=0.45 u0=0.05"),
                (2, 180, "n", "vth0=0.45 u0=0.05"),
                (1, 220, "n", "vth0=0.45 u0=0.05"),
                (1, 180, "n", "vth0=0.4 u0=0.05"),
                (1, 180, "n", "vth0=0.45 u0=0.04"),
                (1, 180, "n", ""), (1, 180, "p", "")]
    cells = []
    for w, l, kind, params in controls:
        n = len(cells)
        rail = "0" if kind == "n" else "vdd"
        cells.append(f"""V{n} d{n} 0 0.7
M{n} d{n} g {rail} {rail} model{n} w={w}u l={l}n
.model model{n} {kind}mos (level=54 {params})
.measure j{n} i(V{n})
""")
    for bias in ("0.7", "0.55", "1", "0.2", "0.8", "0.700000000001", "0.7"):
        n = len(cells)
        cells.append(f"""V{n} d{n} 0 {bias}
M{n} d{n} g 0 0 shared w=1u l=180n
.measure j{n} i(V{n})
""")

    def solve(parts):
        deck.write_text("Vdd vdd 0 1.2\nVg g 0 1\n.model shared nmos (level=54 vth0=0.45 u0=0.05)\n"
                        + "".join(parts) + ".op\n.end\n")
        return simulate(engine, deck)

    separate = {}
    for cell in cells:
        separate.update(solve([cell]))
    for order in (cells, cells[::-1]):
        together = solve(order)
        if together != separate:
            raise ValueError(f"sharing changed a result {together} vs {separate}")


def experiment(binaries, count, repetitions, deck, biases):
    # Count generation, a fresh process, parsing, solving and result decoding.
    # This local implementation comparison uses warm filesystem caches.
    times = {binary: [] for binary in binaries}
    baseline = None
    for rep in range(repetitions):
        for binary in (binaries if rep % 2 == 0 else binaries[::-1]):
            start = time.perf_counter()
            with deck.open("w") as f:
                f.write("Vd d 0 0.9\n.model n nmos (level=54 vth0=0.45 u0=0.05)\n")
                for j in range(biases):
                    f.write(f"V{j} g{j} 0 {0.7+j/10}\n")
                for j in range(count):
                    f.write(f"M{j} d g{j%biases} 0 0 n w=1u l=180n\n")
                f.write(".op\n.measure drain i(Vd)\n.end\n")
            result = simulate(binary, deck)
            times[binary].append(time.perf_counter()-start)
            if baseline is None:
                baseline = result
            elif result != baseline:
                raise ValueError(f"drain mismatch {result} vs {baseline}")
    for binary, elapsed in times.items():
        print(json.dumps(dict(binary=str(binary), count=count, biases=biases, seconds=elapsed,
                              median=statistics.median(elapsed), result=baseline)))


def mirror(binaries, source, deck, repetitions):
    """Alternate binaries, checking all 600 source edits against independent solves."""
    edits = [f"Vcopy.dc={mv}m" for mv in range(-7, 8)]
    golden = []
    for edit in edits:
        row = subprocess.check_output([binaries[0], source, edit], text=True, timeout=10)
        golden.append(json.loads(row)["results"])
    times = {binary: [] for binary in binaries}
    for rep in range(repetitions):
        for binary in (binaries if rep % 2 == 0 else binaries[::-1]):
            start = time.perf_counter()
            deck.write_text(source.read_text())
            commands = "".join(f'{i} "{deck if i == 0 else "-"}" {edit}\n'
                               for i, edit in enumerate(edits * 40))
            text = subprocess.check_output([binary, "--batch", "--reuse"], input=commands,
                                           text=True, timeout=30)
            results = [json.loads(row)["results"] for row in text.splitlines()]
            times[binary].append(time.perf_counter() - start)
            for i, (got, want) in enumerate(zip(results, golden * 40, strict=True)):
                if got != want:
                    raise ValueError(f"{binary} case {i} got {got} vs fresh {want}")
    for binary, elapsed in times.items():
        print(json.dumps(dict(binary=str(binary), cases=600, seconds=elapsed,
                              median=statistics.median(elapsed), voltages=edits, fresh=golden)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", nargs="+", type=Path)
    parser.add_argument("--count", type=int, default=0, help="also time N parallel transistors")
    parser.add_argument("--biases", type=int, default=4, choices=range(1, 7))
    parser.add_argument("--repetitions", type=int, default=7)
    parser.add_argument("--mirror", type=Path, help="also time Vcopy.dc edits on a SKY130 mirror deck")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "test.cir"
        for engine in args.mirch:
            check(engine, path)
        if args.mirror:
            mirror(args.mirch, args.mirror, path, args.repetitions)
        if args.count:
            experiment(args.mirch, args.count, args.repetitions, path, args.biases)
