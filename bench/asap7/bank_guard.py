"""Challenge the role of an ideal supply in the ASAP7 bank reduction."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7.bank import (GOLD, KINDS, MODULE, Q_LIMIT, ROOT, V_LIMIT, column, deck,
                              kind, read, require, result, simulate)


def supplies(args, folder):
    # Split the ideal supply, then put zero-volt ammeters in its three paths.
    # Neither change should move a voltage or the summed delivered charge.
    for supply in ("common", "split", "probes"):
        row = simulate(args, folder, deck(3, range(3), "bdf", supply=supply))
        for i in range(3):
            ref = GOLD[kind(i, 3)]
            sample, _ = column(row, i, 3)
            for key, value in sample.items():
                require(abs(value-ref[key]) <= V_LIMIT, f"{supply} column {i} {key}={value} V")
        charge = 0.
        if supply != "common":
            for group in KINDS:
                value = result(row, group, "C") * (1 if supply == "probes" else -1)
                require(abs(value-GOLD[group]["charge"]) <= Q_LIMIT, f"{supply} {group} {value} C")
                charge += value
        if supply != "split":
            total = -result(row, "total", "C")
            if supply == "probes":
                require(abs(total-charge) <= 1e-22, f"probe charge mismatch {total-charge} C")
            charge = total
        require(abs(charge-sum(v["charge"] for v in GOLD.values())) <= 3*Q_LIMIT,
                f"{supply} delivered {charge} C")
        print(f"{supply} delivered {charge:.12g} C")


def feed(args, folder):
    # At -35.48 mV both sense voltages look good. Only the coupled array
    # loses the addressed zero. Sample the stored pair after deselection.
    for neighbors in (False, True):
        sample = deck(3, range(3) if neighbors else [2], "bdf", supply="feed", shift=35.48)
        sense = .24156706657955906 if neighbors else .2561404153342163
        if args.ngspice:
            ref = read(args.ngspice.resolve(), args.process, 3, True, .05, feed=True,
                       neighbors=neighbors, shift=.03548)
            require(abs(ref["sense"]-sense) <= V_LIMIT and (ref["q"] > ref["qb"]) == neighbors,
                    f"ngspice shared feed disagrees: {ref}")
            sense = ref["sense"]
        for tight in (False, True):
            text = sample.replace("maxstep=1p rtol=.001", "maxstep=.5p rtol=.0001") if tight else sample
            row = simulate(args, folder, text)
            q, qb, observed = (result(row, key) for key in ("l2x15", "r2x15", "sense2"))
            high, low = (q, qb) if neighbors else (qb, q)
            require(high > .76 and low < .01 and abs(observed-sense) <= V_LIMIT,
                    f"shared feed {neighbors=} {tight=} Q={q} V QB={qb} V sense={observed} V")
            print(f"{neighbors=} {tight=} Q={q:.9g} V QB={qb:.9g} V sense={observed:.9g} V")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--process", type=Path, default=ROOT / "out/process/asap7-corners")
    parser.add_argument("--case", choices=("feed", "supplies"), required=True)
    parser.add_argument("--ngspice", type=Path, help="refresh the two shared-feed references")
    args = parser.parse_args()
    if args.ngspice and args.case != "feed":
        parser.error("--ngspice applies only to --case feed")
    args.process = args.process.resolve()
    try:
        require(sha256((args.process / "process.osdi").read_bytes()).hexdigest() == MODULE,
                "expected pinned CMG 107 module")
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "process.lib").symlink_to(args.process / "process.lib")
            (feed if args.case == "feed" else supplies)(args, folder)
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        sys.exit(str(error))


if __name__ == "__main__":
    main()
