"""Cross-check the buck decision and the alternating-cycle counterexample with ngspice."""
import argparse
from pathlib import Path
import re
import subprocess
import sys

from buck import DECK, ROOT, SHORT, compare_reference, design, grade, study


def reference(exe, vin, gain, step):
    deck = DECK.read_text().replace('.include "buck.inc"', DECK.with_suffix(".inc").read_text())
    deck = deck.replace("vin=13.2 gain=11", f"vin={vin} gain={gain}")
    # As in tests/transient/reference.py, ngspice needs explicit overlap
    # capacitors and its additional MOS junction currents suppressed.
    overlaps = " cgs={cgs} cgd={cgd})"
    if deck.count(overlaps) != 1:
        raise ValueError("check the level 1 overlap mapping")
    devices = deck.replace(overlaps, ")")
    devices = re.sub(r"(?m)^(.model \w+ [np]mos .*)\)$", r"\1 is=1e-30)", devices)
    lines = [c for c in devices.splitlines() if not c.startswith((".tran", ".measure", ".end"))]
    lines.extend(["Cgs g sw {cgs}", "Cgd g in {cgd}", "Eread gs 0 g sw 1",
                  ".options reltol=1e-6 vntol=1e-8 method=gear maxord=2",
                  f".tran {step} 165u 0 {step}",
                  ".meas tran low min v(out) from=50.1u to=164u",
                  ".meas tran high max v(out) from=50.1u to=164u",
                  ".meas tran final find v(out) at=164u"])
    for card in deck.splitlines():
        if not card.startswith(".measure") or "ready" in card:
            continue
        _, name, probe, op, *window = card.split()
        if op.startswith("at="):
            op, window = "find", [op]
        elif not any(x.startswith("to=") for x in window):
            window.append("to=164u")
        lines.append(" ".join([".meas", "tran", name, op.replace("integral", "integ"),
                               probe.replace("v(g,sw)", "v(gs)"), *window]))
    if vin == 10.8:
        lines.append(".meas tran ready when v(out)=3.18 rise=last td=50.1u")
    run = subprocess.run([exe, "-n", "-b"], input="\n".join(lines)+"\n.end\n",
                         text=True, capture_output=True, timeout=120)
    if run.returncode or re.search(r"(?im)^\s*error:", run.stdout + run.stderr):
        raise ValueError(f"ngspice {step} {run.stderr[-500:]} {run.stdout[-500:]}")
    m = {k: float(v) for k, v in re.findall(r"(?m)^(\w+)\s*=\s*([-0-9.e+]+)", run.stdout)}
    if not (m["high"] <= 3.42 and m["final"] >= 3.18 and (m["low"] < 3.18) == (vin == 10.8)):
        raise ValueError("reevaluate settling bounds and last crossing")
    return dict(vin=vin, min_v=m["droop"], peak_a=m["peak"], heavy_v=m["heavy_max"]-m["heavy_min"],
                light_v=m["light_max"]-m["light_min"], duty=m["gate"]/50e-6,
                elapsed_s=m.get("ready", 50.1e-6)-50.1e-6, driver_j=-5*m["driver"],
                window_ratio=-1.8*m["output"]/(vin*m["line"]+5*m["driver"]))


def check(label, got, target, factor=1):
    limits = dict(min_v=.001, peak_a=.005, heavy_v=.001, light_v=.001, duty=.001,
                  elapsed_s=20e-9, driver_j=1e-10, window_ratio=.001)
    for key, tol in limits.items():
        if got[key] is None or not abs(got[key]-target[key]) <= factor*tol:
            raise ValueError(f"{label} {key} got {got[key]}, expected {target[key]} ± {factor*tol}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--ngspice", type=Path, default=ROOT / "out/references/bin/ngspice-47")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    with study(DECK, mirch=args.mirch) as base:
        for vin, gain in [(10.8, 11), (13.2, 11), (13.2, 14)]:
            label = f"{vin} V gain {gain}"
            coarse, ref = [reference(args.ngspice, vin, gain, step) for step in ("1n", "0.5n")]
            check(f"ngspice refinement {label}", coarse, ref, .25)
            case = design(base, SHORT[0], vin).edit("gain", gain)
            for run in (case, case.edit("tran.rtol", 5e-5).edit("tran.atol", 2.5e-6)
                             .edit("tran.maxstep", "25n")):
                row = grade(SHORT[0], vin, run.ask())
                check(f"Mirch {label}", row, ref)
                if gain == 11:
                    compare_reference(ref)
                    if row["failed"]:
                        raise ValueError(f"{label} unexpectedly failed {row['failed']}")
                elif not (row["efficiency"] is None and row["window_ratio"] > 1
                          and "efficiency" in row["unavailable"] and "heavy_ripple" in row["failed"]):
                    raise ValueError(f"{label} accepted a spurious efficiency")
            if args.show:
                print(label, ref)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, ValueError, RuntimeError, OSError, subprocess.SubprocessError) as error:
        sys.exit(f"Buck reference failed: {error}")
