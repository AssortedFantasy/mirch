"""Sweep gate, body and source/drain contacts on the nominal VTG coefficients."""

import argparse
from itertools import product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

if __package__:
    from . import latch
else:
    import latch


MODES = ["".join(x) for x in product("013", "01", "01")]


def cards(library, mode):
    # Only the two single-line cards emitted by the academic converter.
    # Keep the installed sections unchanged. This is a deliberate 4.8.3
    # stress experiment on coefficients normally evaluated as 4.5.
    nominal = re.search(r"(?ims)^\.lib nom\s*$\n(.*?)^\.endl nom\s*$", library)
    if not nominal:
        raise ValueError("expected a NOM section in the converted FreePDK45 process.lib")
    lines = []
    for kind in ("nmos", "pmos"):
        matches = re.findall(rf"(?im)^\.model {kind}_vtg {kind} \(.*\)$", nominal[1])
        if len(matches) != 1:
            raise ValueError(f"expected one converted {kind}_vtg card")
        line = matches[0]
        for key, value in zip(("version", "rgatemod", "rbodymod", "rdsmod"), ("4.8.3", *mode)):
            line, count = re.subn(rf"\b{key}=[^\s)]+", f"{key}={value}", line)
            if count != 1:
                raise ValueError(f"expected one {key} selector in {kind}_vtg")
        lines.append(line)
    return "\n".join(lines)


def ring():
    rows = ["* Five-stage ring", "Vdd vdd 0 1", "Iinit n0 0 pulse(0 50u 0 1p 1p 5p 10n)"]
    for i in range(5):
        y = f"n{(i+1)%5}"
        rows += [f"Mp{i} {y} n{i} vdd vdd pmos_vtg w=360n l=50n ad=3e-14 as=3e-14 pd=900n ps=900n",
                 f"Mn{i} {y} n{i} 0 0 nmos_vtg w=180n l=50n ad=2e-14 as=2e-14 pd=600n ps=600n",
                 f"C{i} {y} 0 1f"]
    return "\n".join(rows + [".tran 1p 300p", ".measure second v(n0) rise=2 level=.5",
                             ".measure third v(n0) rise=3 level=.5",
                             ".measure sample v(n0) at=250p", ".end"])


def sampler():
    return """* Complementary sampling switch
Vdd vdd 0 1
Vin in 0 sin(.5 .3 1G)
Vclk clk 0 pulse(0 1 50p 5p 5p 100p 250p)
Vclkb clkb 0 pulse(1 0 50p 5p 5p 100p 250p)
Mn in clk out 0 nmos_vtg w=500n l=50n ad=5e-14 as=5e-14 pd=1.2u ps=1.2u
Mp in clkb out vdd pmos_vtg w=1u l=50n ad=1e-13 as=1e-13 pd=2.2u ps=2.2u
Ch out 0 20f
.tran 2p 400p
.measure sample v(out) at=200p
.measure held v(out) at=245p
.end"""


def adder():
    rows = ["* Eight 28-transistor mirror adders", "VDD vdd 0 1", "VSS vss 0 0",
            ".subckt FA A B Ci S Co VDD VSS"]
    # Pull-down conditions for the inverted carry and sum are
    # Ci(A+B)+AB and Cob(A+B+Ci)+ABCi. Mirror each pull-up tree.
    for kind, rail, width in (("p", "VDD", 180), ("n", "VSS", 90)):
        def fet(i, d, g, s):
            rows.append(f"M{kind}{i} {d} {g} {s} {rail} {kind}mos_vtg w={width}n l=45n")

        fet(1, kind+"ab", "A", rail)
        fet(2, kind+"ab", "B", rail)
        fet(3, "Cob", "Ci", kind+"ab")
        fet(4, kind+"a", "A", rail)
        fet(5, "Cob", "B", kind+"a")
        for i, gate in enumerate(("A", "B", "Ci"), 6):
            fet(i, kind+"any", gate, rail)
        fet(9, "Sb", "Cob", kind+"any")
        fet(10, kind+"u", "A", rail)
        fet(11, kind+"v", "B", kind+"u")
        fet(12, "Sb", "Ci", kind+"v")
        fet(13, "Co", "Cob", rail)
        fet(14, "S", "Sb", rail)
    rows.append(".ends")
    for i in range(8):
        rows += [f"Va{i} a{i} 0 {1-i%2}", f"Vb{i} b{i} 0 {i%2}"]
    rows.append("Vc0 c0 0 pwl(0 0 50p 0 60p 1)")
    for i in range(8):
        rows.append(f"Xfa{i} a{i} b{i} c{i} s{i} c{i+1} vdd vss FA")
    rows += [".tran 2p 500p", ".measure carry v(c8) rise=1 level=.5"]
    for node in [f"s{i}" for i in range(8)] + ["c8"]:
        for ps in (25, 500):
            rows.append(f".measure {node}_{ps} v({node}) at={ps}p")
    return "\n".join(rows + [".end"])


def validate(name, values):
    if not all(map(math.isfinite, values.values())):
        raise ValueError(f"{name} invalid observation")
    if name in ("latch", "array"):
        return latch.validate(name, values)
    if name == "ring":
        period = values["third"] - values["second"]
        if not 10e-12 < period < 150e-12:
            raise ValueError(f"unexpected ring period {period} s")
    elif name == "sampler":
        # At opening Vin is about .75 V. Leakage and feedthrough can
        # shift the held value. A short to the input follows it to .8 V.
        if abs(values["sample"] - .75) > .025 or abs(values["held"] - values["sample"]) > .01:
            raise ValueError(f"sample or hold outside window {values}")
    elif name == "adder":
        for ps, word in ((25, 0x55+0xaa), (500, 0x55+0xaa+1)):
            for bit in range(9):
                node = f"s{bit}" if bit < 8 else "c8"
                voltage = values[f"{node}_{ps}"]
                if abs(voltage - ((word >> bit) & 1)) > .05:
                    raise ValueError(f"{node} at {ps} ps was {voltage} V for word {word}")
        if not 50e-12 < values["carry"] < 500e-12:
            raise ValueError(f"unexpected carry crossing {values['carry']} s")


def reference(ngspice, name, deck):
    # Keep the entire accepted trace. Some ngspice failures leave both
    # exit status zero and a file ending exactly at the first breakpoint.
    output, stop = {"adder": ("c8", 500), "ring": ("n0", 300), "sampler": ("out", 400)}[name]
    options = ("reltol=1e-5 abstol=1e-12 vntol=1e-7 chgtol=1e-16" if name == "adder" else
               "reltol=1e-6 abstol=1e-15 vntol=1e-9 chgtol=1e-21")
    text = deck.partition(".tran")[0] + f""".option klu method=gear maxord=2 {options}
.control
set num_threads=1
set numdgt=17
tran .05p {stop}p 0 .05p
wrdata wave v({output})
quit
.endc
.end
"""
    with TemporaryDirectory() as work:
        path = Path(work) / "check.cir"
        path.write_text(text)
        # The reference may override OMP_NUM_THREADS on a multicore host.
        env = dict(os.environ, OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", OPENBLAS_NUM_THREADS="1")
        run = subprocess.run([ngspice.resolve(), "-n", "-b", path], cwd=work, text=True,
                             capture_output=True, env=env, timeout=120)
        wave = Path(work) / "wave"
        if run.returncode or "ngspice-47" not in run.stdout or not wave.exists():
            raise ValueError(f"ngspice failed {run.stderr[-500:]}")
        rows = [tuple(map(float, line.split())) for line in wave.read_text().splitlines()]
    if (not rows or rows[0][0] != 0 or not math.isclose(rows[-1][0], stop*1e-12)
            or not all(len(row) == 2 and all(map(math.isfinite, row)) for row in rows)):
        raise ValueError(f"incomplete ngspice trace {run.stderr[-500:]}")
    rises = []
    for (t, a), (end, b) in zip(rows, rows[1:]):
        if name == "sampler" and t < 200e-12 <= end:
            return "sample", a + (b-a)*(200e-12-t)/(end-t), 5e-6
        if a < .5 <= b:
            rises.append(t + (end-t)*(.5-a)/(b-a))
    if name == "ring" and len(rises) >= 3:
        return "third", rises[2], 5e-14
    if name == "adder" and len(rises) == 1:
        return "carry", rises[0], 5e-14
    raise ValueError(f"unresolved ngspice observation for {name}, rises {rises}")


def main():
    circuits = dict(latch=latch.latch, array=latch.array, ring=ring, sampler=sampler, adder=adder)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("--circuit", choices=circuits, nargs="+", default=list(circuits))
    parser.add_argument("--mode", choices=MODES, nargs="+", default=MODES)
    parser.add_argument("--method", choices=["auto", "bdf", "trap", "sdirk2"], nargs="+", default=["auto"])
    parser.add_argument("--ngspice", type=Path, help="also check ring, sampler and adder against ngspice 47")
    parser.add_argument("--report", action="store_true", help="write one JSON result per run")
    args = parser.parse_args()
    library = args.library.read_text()
    references = {}
    for circuit, mode, method in product(args.circuit, args.mode, args.method):
        start = time.perf_counter()
        title, body = circuits[circuit]().split("\n", 1)
        deck = f"{title}\n{cards(library, mode)}\n{body}\n"
        try:
            run = subprocess.run([args.mirch.resolve(), "-", f"tran.method={method}"],
                                 input=deck, text=True, capture_output=True, timeout=120)
            data = json.loads(run.stdout)
            if run.returncode or data["status"] != "ok":
                raise ValueError(data.get("error", data))
            values = {k: v["value"] for k, v in data["results"].items()}
            validate(circuit, values)
            wall = time.perf_counter()-start
            ref = None
            if args.ngspice and circuit in ("ring", "sampler", "adder"):
                key = (circuit, mode)
                if key not in references:
                    references[key] = reference(args.ngspice, circuit, deck)
                probe, expected, limit = references[key]
                ref = {probe: expected}
                if abs(values[probe] - expected) > limit:
                    raise ValueError(f"{probe} got {values[probe]}, expected {expected} within {limit}")
        except (OSError, subprocess.SubprocessError, KeyError, ValueError) as error:
            raise ValueError(f"{circuit} {mode} {method} failed {error}") from error
        if args.report:
            print(json.dumps(dict(circuit=circuit, mode=mode, method=method,
                                  wall_s=wall, result=data, ngspice=ref,
                                  diagnostics=run.stderr.splitlines())), flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))
