"""Re-run both grids, compare complete windows and save raw SI results as CSV."""

import csv
import itertools
import json
import math
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUTPUT = ROOT / "out/handoff"
MIRCH = ROOT / "out/mirch"
NAMES = ("before", "running", "dropped", "restarted", "supplied", "returned")
FINE = ("tran.maxstep=25n", "tran.rtol=1e-7", "tran.atol=1e-10")


def simulate(deck, *edits):
    cmd = [str(MIRCH), str(deck), *edits]
    run = subprocess.run(cmd, check=False, capture_output=True, text=True, timeout=15)
    if run.returncode:
        raise RuntimeError(f"{cmd}: {run.stderr} {run.stdout}")
    reply = json.loads(run.stdout)
    if reply["status"] != "ok" or reply["solve"] != "ok":
        raise RuntimeError(f"{cmd}: {reply}")
    values = {}
    for key, item in reply["results"].items():
        expected = "A" if key in NAMES[4:] else "V"
        if (
            item["status"] != "ok"
            or item["unit"] != expected
            or not math.isfinite(item["value"])
        ):
            raise RuntimeError(f"{cmd} {key}: {item}")
        values[key] = item["value"]
    return values


def margins(h, v):
    return (
        0.3 * h - v["before"],
        v["running"] - 0.7 * h,
        0.3 * h - v["dropped"],
        v["restarted"] - 0.7 * h,
        0.002 + v["supplied"],
        0.002 - v["returned"],
    )


def main():
    original = simulate(HERE.parent / "reset/board.cir")
    print(f"Original nominal V(reset) at 455 us = {original['dropped']:.9g} V")
    if original["dropped"] < 0.3 * 1.8:
        raise RuntimeError("Unexpected passing original board")
    rows = []
    hold = {100: [], 10000: []}
    worst = [math.inf] * 6
    changes = [0.0] * 6
    for corner in itertools.product(
        (1.62, 1.98), (1, 10), (14850, 15150), (9, 11), (1188, 1212)
    ):
        h, load, rc, c, rd = corner
        edits = (
            f"H={h}",
            f"Rin.r={load}Meg",
            f"Rcharge.r={rc}",
            f"Cstore.c={c}n",
            f"Rdis.r={rd}",
        )
        grids = []
        for grid, extra in (("base", ()), ("fine", FINE)):
            v = simulate(
                HERE / "fix.cir", *edits, *extra, "--ask", "cut v(reset) at=401u"
            )
            for i, margin in enumerate(margins(h, v)):
                if margin <= 0:
                    raise RuntimeError(f"{edits} {grid} {NAMES[i]} margin {margin}")
                worst[i] = min(worst[i], margin)
            numbers = [v[k] for k in NAMES]
            grids.append(numbers)
            rows.append([*corner, grid, *numbers])
            # Change just the off-state supply impedance. Preserve capacitor
            # voltage at the end of the fall. This circuit has no rail storage.
            for bleed, readings in hold.items():
                off = simulate(
                    HERE / "release.cir",
                    *edits[1:],
                    *extra,
                    f"Cstore.ic={v['cut']:.17g}",
                    f"Rbleed.r={bleed}",
                )
                if not 0 <= off["sag"] <= off["dropped"] <= v["cut"] <= h:
                    raise RuntimeError(f"Unexpected off-state {off} at {corner}")
                readings.append(off["dropped"] / h)
        for i, (a, b) in enumerate(zip(*grids)):
            changes[i] = max(changes[i], abs(a - b))
    if len(rows) != 64:
        raise RuntimeError("Missing corner")
    print("Minimum headroom across both grids and maximum grid difference")
    for i, key in enumerate(NAMES):
        unit = "V" if i < 4 else "A"
        print(f"{key:10} {worst[i]:.10g} {unit}   {changes[i]:.5g} {unit}")
        if changes[i] > worst[i] / 100:
            raise RuntimeError(f"{key} grid difference exceeds 1% of margin")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with (OUTPUT / "results.csv").open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(
            [
                "H_V",
                "Rin_Mohm",
                "Rcharge_ohm",
                "Cstore_nF",
                "Rdis_ohm",
                "grid",
                *(k + "_V" for k in NAMES[:4]),
                "i_min_A",
                "i_max_A",
            ]
        )
        writer.writerows(rows)
    print("PASS 32 corners x 2 grids")
    for resistance, ratios in hold.items():
        print(
            f"Off-state {resistance} ohm, reset/H at 455 us {min(ratios):.6f} to {max(ratios):.6f}"
        )
    if max(hold[100]) >= 0.295 or min(hold[10000]) <= 0.342:
        raise RuntimeError("Off-state discharge violates the analytical bounds")


if __name__ == "__main__":
    main()
