"""Check DC logic levels of public ASAP7 cells against Boolean definitions."""

import argparse
import concurrent.futures
import itertools
import json
from pathlib import Path
import re
import subprocess
import tempfile


def function(name):
    gate = name.split("x", 1)[0]
    if gate in ("INV", "BUF"):
        return lambda pins: pins["A"] ^ (gate == "INV")
    if gate in ("MAJ", "MAJI"):
        return lambda pins: (sum(pins.values()) >= 2) ^ gate.endswith("I")
    if gate in ("XOR2", "XNOR2"):
        return lambda pins: pins["A"] ^ pins["B"] ^ (gate == "XNOR2")
    if gate in ("MUX2", "MUX2I"):
        return lambda pins: pins["B" if pins["S"] else "A"] ^ gate.endswith("I")
    if re.fullmatch(r"N?(AND|OR)\d", gate):
        op = all if "AND" in gate else any
        return lambda pins: op(pins.values()) ^ gate.startswith("N")
    if match := re.fullmatch(r"(AO|OA)(I?)(\d+)", gate):
        first, second = (all, any) if match[1] == "AO" else (any, all)

        def evaluate(pins):
            groups = {}
            for pin, value in sorted(pins.items()):
                groups.setdefault(pin[0], []).append(value)
            assert "".join(str(len(g)) for g in groups.values()) == match[3], name
            return second(first(g) for g in groups.values()) ^ bool(match[2])

        return evaluate
    return None


def patterns(count, exhaustive):
    if exhaustive or count <= 5:
        yield from itertools.product((0, 1), repeat=count)
    else:
        for initial in (0, 1):
            yield (initial,) * count
            for index in range(count):
                yield tuple(initial ^ (i == index) for i in range(count))


def check(args, directory, corner, view, name, pins):
    evaluate = function(name)
    inputs = [pin for pin in pins if pin not in ("VDD", "VSS", "Y")]
    sources = [f"V{pin} {pin} 0 {{p{pin}}}" for pin in inputs]
    parameters = [f"p{pin}=0" for pin in inputs]
    signals = " ".join(inputs + ["Y"])
    deck = "\n".join([
        f'.lib "{directory.parent}/process.lib" {corner}',
        f'.include "{directory}/{view}/{name}.inc"',
        ".global VDD VSS", "Vp VDD VSS .7", "Vn VSS 0 0",
        ".param " + " ".join(parameters), *sources,
        f"Xtop {signals} socket", f".subckt socket {signals}",
        f"Xu {' '.join(pins)} {name}", ".ends",
        ".op", ".measure out v(Y,VSS)", "",
    ])
    label = f"{directory.name}/{corner}/{view}/{name}"
    vectors = list(patterns(len(inputs), args.exhaustive))
    result = dict(cell=label, vectors=len(vectors), failed=0, worst_error_V=0)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "gate.cir"
        path.write_text(deck)
        cases = []
        for bits in vectors:
            overrides = " ".join(f"p{k}={.7 if v else 0}" for k, v in zip(inputs, bits))
            cases.append(f"v{len(cases)} {path if not cases else '-'} {overrides}\n")
        try:
            process = subprocess.run([args.mirch, "--osdi", args.osdi, "--threads", "1",
                                      "--batch", "--reuse"], input="".join(cases),
                                     text=True, capture_output=True, timeout=60)
            rows = [json.loads(line) for line in process.stdout.splitlines()]
            if len(rows) != len(vectors):
                raise ValueError(f"expected {len(vectors)} cases, got {len(rows)}. {process.stderr}")
        except (ValueError, subprocess.TimeoutExpired) as error:
            return dict(result, failed=len(vectors), error=str(error))
    for i, (bits, row) in enumerate(zip(vectors, rows, strict=True)):
        pins_in = dict(zip(inputs, bits))
        expected = .7 if evaluate(pins_in) else 0.
        if row.get("case") == f"v{i}" and row.get("status") == "ok":
            voltage = row["results"]["out"]["value"]
            error = abs(voltage - expected)
            result["worst_error_V"] = max(error, result["worst_error_V"])
            if error < .07:
                continue
        result["failed"] += 1
        result.setdefault("first_failure", dict(inputs=pins_in, expected_V=expected, actual=row))
    if process.returncode and not result["failed"]:
        raise RuntimeError(f"{label} exited {process.returncode}. {process.stderr}")
    return result


def cells(args):
    for manifest in sorted(args.kit.glob("*/cells.json")):
        if args.flavor and manifest.parent.name not in args.flavor:
            continue
        for name, record in json.loads(manifest.read_text())["cells"].items():
            if function(name) and (not args.cell or name == args.cell):
                for view in args.view or ("schematic", "extracted"):
                    for corner in args.corner or ("tt", "ff", "ss"):
                        yield manifest.parent, corner, view, name, record["ports"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("kit", type=Path)
    parser.add_argument("--osdi", required=True, type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--flavor", action="append")
    parser.add_argument("--corner", action="append")
    parser.add_argument("--view", action="append", choices=("schematic", "extracted"))
    parser.add_argument("--cell")
    parser.add_argument("--exhaustive", action="store_true", help="also enumerate all vectors on wide gates")
    args = parser.parse_args()
    args.kit = args.kit.resolve()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    count = failed = 0
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for row in pool.map(lambda spec: check(args, *spec), cells(args)):
            print(json.dumps(row), flush=True)
            count += row["vectors"]
            failed += row["failed"]
    if not count:
        parser.error("no matching cells, prepare a kit with examples/asap7/cells.py")
    if failed:
        raise SystemExit(f"{failed}/{count} vectors failed")


if __name__ == "__main__":
    main()
