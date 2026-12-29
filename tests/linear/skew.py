"""Swap a complementary pair of ASAP7 buses while carry glitches."""

import argparse
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import time

if __package__:
    from .ripple import CONTROLS, ROOT, VDD, cell, simulate, sources
else:
    from ripple import CONTROLS, ROOT, VDD, cell, simulate, sources


def deck(process, seed, control, slew):
    rng = random.Random(seed)
    corner = ["tt", "ff", "ss"][seed % 3]
    feed = "2.5" if seed % 4 < 2 else "1e-4"
    rise = slew or [.8, 4, 20][(seed+1) % 3]
    glitch = [5, 15, 33, 55][seed % 4]
    carry = "0.7 0" if seed % 2 else "0 0.7"
    rtol, atol = CONTROLS[control]
    rows = [f"* 4bit skew + {glitch}p glitch + {rise}p rise", f'.lib "{process}/process.lib" {corner}',
            f".options reltol={rtol} vntol={atol}".replace("e-0", "e-"),
            "Vbat raw 0 .7", f"Rfeed raw rail {feed}",
            "Vreturn ref 0 0", "Cpad rail ref 5f", *cell("28t_out"),
            f"Vcarry c0 0 pulse({carry} 20p {rise}p {rise}p {glitch}p 1000p)"]
    loads = []
    for i in range(4):
        for x, bit in [("a", (i+1) % 2), ("b", i % 2)]:
            t = rng.randrange(5, 58)
            rows.append(f"V{x}{i} {x}{i} 0 pwl(0 {bit*VDD} {t}p {bit*VDD} {t+rise}p {(1-bit)*VDD})")
        loads.append(rng.choice([.33, 1, 2, 4]))
        rows.extend([f"Xb{i} a{i} b{i} c{i} s{i} c{i+1} rail ref bit", f"Cs{i} s{i} 0 {loads[i]}f",
                     f"Cc{i} s{i} c{i+1} .08f"])
    rows.append(".tran 1p 500p")
    rows.extend(f".measure q{x} i(V{x}) integral" for x in sources(4))
    for node in ("s0", "s1", "s2", "s3", "c4"):
        for name, op in [("pre", "at=0"), ("end", "at=500p"), ("hi", "max"), ("lo", "min"), ("mean", "avg")]:
            rows.append(f".measure {name}_{node} v({node}) {op}")
    stimulus = dict(corner=corner, slew_ps=rise, glitch_ps=glitch, feed_ohm=float(feed), loads_fF=loads)
    return stimulus, "\n".join(rows + [".end", ""])


def run(args, seed, row):
    before = time.monotonic()
    stimulus, net = deck(args.process, seed, args.control, args.slew)
    row.update(stimulus)
    v = simulate(args, net, args.method, row)
    # Crosstalk and pad capacitances are internal. Only the explicit
    # sum loads and voltage sources cross the cut to true ground.
    delta = math.fsum(c*1e-15*(v[f"end_s{i}"]-v[f"pre_s{i}"])
                      for i, c in enumerate(stimulus["loads_fF"]))
    balance = delta + math.fsum(v["q"+x] for x in sources(4))
    word = 15 + seed % 2  # 0b0101 + 0b1010 + the initial carry
    error = 0
    for i, node in enumerate(("s0", "s1", "s2", "s3", "c4")):
        expected = ((word >> i) & 1)*VDD
        for op in ("pre", "end", "mean"):
            value = v[f"{op}_{node}"]
            if not v[f"lo_{node}"]-1e-9 <= value <= v[f"hi_{node}"]+1e-9:
                raise ValueError(f"extrema exclude {op} on {node}")
            if op != "mean":
                error = max(error, abs(value-expected))
    row.update(values=v, logic_error_V=error, balance_C=balance, wall_s=time.monotonic()-before)
    if error > VDD/10 or not v["qbat"] < 0 or abs(balance) > 8e-19:
        raise ValueError("incorrect output word, supply polarity or integrated KCL")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    p.add_argument("--process", type=Path, default=ROOT / "out/process/asap7-corners")
    p.add_argument("--osdi", type=Path, help="CMG module (default PROCESS/process.osdi)")
    p.add_argument("--seeds", type=int, nargs="+", default=[2])
    p.add_argument("--slew", type=float, help="override transition duration in ps at every corner")
    p.add_argument("--control", choices=CONTROLS, default="std")
    p.add_argument("--method", choices=["auto", "bdf", "sdirk2", "trap"], default="bdf")
    p.add_argument("--timeout", type=float, default=60)
    args = p.parse_args()
    args.process = args.process.resolve()
    args.osdi = args.osdi.resolve() if args.osdi else args.process / "process.osdi"
    if args.slew is not None and not 0 < args.slew <= 50:
        p.error("expected --slew in (0, 50] ps")
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        p.error("expected a positive --timeout in seconds")
    failed = False
    for seed in args.seeds:
        row = dict(seed=seed, control=args.control, method=args.method)
        try:
            run(args, seed, row)
        except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
            row["error"] = str(error)
            failed = True
        print(json.dumps(row), flush=True)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
