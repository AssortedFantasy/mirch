"""Replay the ASAP7 adder operating points with a sensed supply."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
VDD = .7


def cell(kind):
    """Synthesize the pull-up and pull-down networks from the same self-dual functions."""
    inverted = kind == "alt_rail"
    pins = "sn cn" if inverted else "sum carry"
    lines = [f".subckt bit a b cin {pins} hi lo"]

    def network(out, *branches):
        # Each layer is a parallel group. Stack layers from rail to output.
        for channel, rail in (("p", "hi"), ("n", "lo")):
            for layers in branches:
                source = rail
                for i, gates in enumerate(layers):
                    drain = out if i == len(layers)-1 else f"tap{len(lines)}"
                    for gate in gates:
                        lines.append(f"M{len(lines)} {drain} {gate} {source} {rail} "
                                     f"{channel}mos_rvt l=21n nfin=3")
                    source = drain

    # Carry = AB + Cin(A+B). Sum = ABCin + !Carry(A+B+Cin).
    # Move the parallel group between the output and rail ends of each stack.
    near_output = kind == "28t_out"
    for out, inputs, enable in (("cn", ("a", "b"), "cin"),
                                ("sn", ("a", "b", "cin"), "cn")):
        layers = (inputs, (enable,))
        series = inputs[::-1] if near_output and out == "sn" else inputs
        network(out, layers[::-1] if near_output else layers, [(g,) for g in series])
    if inverted:
        lines.extend([".ends", ".subckt inv in y hi lo"])
        network("y", [("in",)])
    else:
        network("carry", [("cn",)])
        network("sum", [("sn",)])
    return lines + [".ends"]


def deck(kind, bits, resistance, process, corner="tt", temp=None):
    lines = [f'.lib "{process}/process.lib" {corner}', f"Vbat raw 0 {VDD}",
             f"Rfeed raw probe {resistance}",
             "Vmeter probe rail 0", "Vreturn ref 0 0", *cell(kind)]
    for i in range(bits):
        lines += [f"Va{i} a{i} 0 {(1-i%2)*VDD}", f"Vb{i} b{i} 0 {(i%2)*VDD}"]
    lines.append(f"Vcarry c0 0 {VDD}")
    alt = kind == "alt_rail"
    for i in range(bits):
        # In alternating cells, complement both operands to match the carry
        # polarity. The inverted cell then delivers the true sum and carry.
        complement = alt and i%2
        if complement:
            for x in ("a", "b"):
                lines.append(f"X{x}{i} {x}{i} {x}{i}n rail ref inv")
        suffix = "n" if complement else ""
        sn = f"s{i}n" if alt and not complement else f"s{i}"
        lines.append(f"Xbcell{i} a{i}{suffix} b{i}{suffix} c{i} {sn} c{i+1} rail ref bit")
        if alt and not complement:
            lines.append(f"Xs{i} {sn} s{i} rail ref inv")
    if temp is not None:
        lines.append(f".temp {temp}")
    lines.extend([".op", ".measure feed i(Vbat)", ".measure meter i(Vmeter)", ".measure rail v(rail)"])
    lines.extend(f".measure s{i} v(s{i})" for i in range(bits))
    return "\n".join(lines + [f".measure carry v(c{bits})", ".end", ""])


def run(args, kind, bits, resistance, corner="tt", temp=None):
    text = deck(kind, bits, resistance, args.process, corner, temp)
    proc = subprocess.run([args.mirch, "--osdi", args.process / "process.osdi", "-"],
                          input=text, text=True, capture_output=True, timeout=60)
    if proc.returncode:
        raise ValueError(proc.stderr.strip() or proc.stdout.strip())
    row = json.loads(proc.stdout)
    if row["status"] != "ok":
        raise ValueError(f"unexpected simulation result {row['status']}")
    def value(key, unit):
        sample = row["results"][key]
        if sample["status"] != "ok" or sample["unit"] != unit:
            raise ValueError(f"expected {unit} at {key}, got {sample}")
        return sample["value"]

    # A + complement(A) + 1 = 2**bits. Check each output independently.
    for i in range(bits+1):
        name = "carry" if i == bits else f"s{i}"
        sample = value(name, "V")
        want = VDD if i == bits else 0
        if not abs(sample-want) < VDD/10:
            raise ValueError(f"expected {name} near {want} V, got {sample}")
    # The battery and ammeter see the same current with opposite signs.
    # Compare IR with the rounded node difference in voltage units. A
    # valid micro-ohm contact can drop much less than one ulp of the rail.
    feed, meter, rail = value("feed", "A"), value("meter", "A"), value("rail", "V")
    if not 0 < meter or not math.isclose(-feed, meter, rel_tol=1e-8):
        raise ValueError(f"supply KCL mismatch: battery {feed} A, ammeter {meter} A")
    if not abs(VDD - rail - resistance*meter) <= 4*math.ulp(VDD):
        raise ValueError(f"feed drop {VDD-rail} V, IR {resistance*meter} V")
    stats = row["stats"]
    eta = stats["worst_backward_error"]
    if not 0 <= eta <= 1e-10:
        raise ValueError(f"excessive componentwise backward error {eta}")
    return dict(kind=kind, bits=bits, ohms=resistance, corner=corner, temp_C=temp, meter_A=meter,
                solves=stats["solves"],
                newton=stats["newton"], eta=eta, carry_V=row["results"]["carry"]["value"],
                max_abs_sum_V=max(abs(row["results"][f"s{i}"]["value"]) for i in range(bits)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--process", type=Path, default=ROOT / "out/process/asap7-corners")
    parser.add_argument("--corners", action="store_true",
                        help="run the 8-bit micro-ohm cases at three temperatures across TT, SS and FF")
    args = parser.parse_args()
    args.process = args.process.resolve()
    layouts = ("28t_out", "28t_rail", "alt_rail")
    cases = (product(layouts, (8,), (1e-6,), ("tt", "ss", "ff"), (-40, 25, 125))
             if args.corners else product(layouts, (8, 16), (1e-4, 1e-5, 1e-6), ("tt",), (None,)))
    for kind, bits, resistance, corner, temp in cases:
        try:
            print(json.dumps(run(args, kind, bits, resistance, corner, temp)), flush=True)
        except (ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
            sys.exit(f"{kind} {bits} bits {resistance} ohm {corner} temp={temp} failed with {exc}")


if __name__ == "__main__":
    main()
