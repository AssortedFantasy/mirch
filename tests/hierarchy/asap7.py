"""Optional global-rail test against explicit pins in prepared ASAP7 libraries."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess


def implicit_rail(cell, corner):
    # Use the whole library in the nested case. Only the invoked standard
    # cell should draw current. Keep explicit pins on the unmodified cell.
    title, include, body = cell.read_text().split("\n", 2)
    assert include.startswith(".include ")
    statements = body.splitlines()
    index = next(i for i, s in enumerate(statements) if s.startswith("Xu "))
    call = statements[index]
    pins = call.split()[1:-1]
    assert "vdd" in pins
    signals = " ".join(p for p in pins if p not in ("vdd", "0"))
    statements[index] = f"""Xtop {signals} socket
.subckt socket {signals}
{call}
.ends
.global VDD"""
    kit = cell.parent.parent
    view = cell.stem.split("-")[1]
    return "\n".join([title, f'.lib "{kit}/process.lib" {corner}',
                      f'.include "{cell.parent}/{view}.inc"', *statements, ".end", ""])


def check(args, path):
    name = str(path.relative_to(args.kit))
    cmd = [args.mirch, "--threads", "1", "--osdi", args.osdi]

    def run(file, deck=None):
        p = subprocess.run([*cmd, file], input=deck, text=True, capture_output=True, timeout=60)
        d = json.loads(p.stdout)
        expected = "incomplete" if name == "sram/ss/flop-extracted.cir" else "ok"
        if (d.get("solve") != "ok" or d.get("status") != expected
                or p.returncode != int(expected == "incomplete")):
            raise ValueError(f"{file} {d.get('error', d.get('results', p.stderr))}")
        return d["results"]

    try:
        explicit = run(path)
        nested = run("-", implicit_rail(path.parent.parent / (path.stem+".inc"), path.parent.name))
        if explicit != nested:
            raise ValueError(f"explicit pins {explicit}, global {nested}")
        if nested["charge"]["value"] >= 0:
            raise ValueError(f"expected delivered charge, got {nested}")
        # A high B sensitizes the NAND. Reset sets QN high before
        # sampling D high, then low. The mux and inverted sum start low.
        crossings = [nested[k] for k in ("rise", "fall")]
        # With the shipped stimuli ngspice also keeps this slow
        # extracted flop above 350 mV for the full 300 ps.
        if name == "sram/ss/flop-extracted.cir":
            if any(k["status"] != "no_crossing_in_window" for k in crossings):
                raise ValueError(f"expected a missed pulse, got {nested}")
            return dict(cell=name, results=nested, status="no_crossing_in_window")
        if any(k["status"] != "ok" for k in crossings):
            raise ValueError(f"expected two crossings, got {nested}")
        rise, fall = (k["value"] for k in crossings)
        if (rise > fall) != path.stem.startswith(("nand-", "flop-")):
            raise ValueError(f"unexpected crossing order {nested}")
        return dict(cell=name, results=nested)
    except (ValueError, subprocess.TimeoutExpired, KeyError, TypeError) as error:
        return dict(cell=name, error=str(error))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("kit", type=Path, help="ASAP7 project with all corners and installed cells")
    parser.add_argument("--osdi", required=True, type=Path, help="trusted BSIM-CMG 107 module")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    args.kit = args.kit.resolve()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    decks = [manifest.parent / corner / f"{cell}-{view}.cir"
             for manifest in sorted(args.kit.glob("*/cells.json"))
             for corner in ("tt", "ff", "ss")
             for cell in ("nand", "mux", "adder", "flop")
             for view in ("schematic", "extracted")]
    if not decks:
        parser.error("no prepared library decks, run examples/asap7/cells.py for this project")
    with ThreadPoolExecutor(args.jobs) as pool:
        failed = 0
        for row in pool.map(lambda deck: check(args, deck), decks):
            print(json.dumps(row), flush=True)
            failed += "error" in row
    if failed:
        raise SystemExit(f"{failed}/{len(decks)} failed")


if __name__ == "__main__":
    main()
