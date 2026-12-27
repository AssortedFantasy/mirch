"""Audit indexed bank delay and charge against two independently driven flat chains."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
NAMES = ("rise", "fall", "edited_rise", "edited_fall", "charge")
LIMIT_S = 1e-13
LIMIT_CHARGE_REL = 2e-4


def ng_reference(binary, tmp, step_ps):
    # The two source currents are observable separately. Avoid both X
    # parameter propagation and the conditioning of a huge MOS multiplier.
    deck = ["two independent six-stage chains",
            "Vin in 0 pulse(0 1.8 1n 100p 100p 2n 5n)",
            ".option klu reltol=1e-7 gmin=1e-20 abstol=1e-15 vntol=1e-11",
            ".model nmod nmos (level=1 vto=0.45 kp=200u lambda=0.04 is=1e-30)",
            ".model pmod pmos (level=1 vto=-0.45 kp=100u lambda=0.04 is=1e-30)"]
    for tag, load in (("a", 20), ("b", 40)):
        rail = f"vdd{tag}"
        deck.append(f"V{tag} {rail} 0 1.8")
        x = "in"
        for i in range(1, 7):
            y = f"{tag}{i}"
            deck.extend([f"Mn{y} {y} {x} 0 0 nmod w=1u l=180n",
                         f"Mp{y} {y} {x} {rail} {rail} pmod w=2u l=180n",
                         f"C{y} {y} 0 {load if i == 6 else 10}f"])
            x = y
    deck.extend([f".tran {step_ps}p 5n 0 {step_ps}p", ".control", "set numdgt=17",
                 "set wr_singlescale", "set wr_vecnames", "run",
                 "wrdata values.txt v(a6) v(b6) i(va) i(vb)", ".endc", ".end"])
    (tmp / "gold.cir").write_text("\n".join(deck) + "\n")
    p = subprocess.run([binary, "-n", "-b", "gold.cir"], cwd=tmp,
                       env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=30,
                       text=True, capture_output=True)
    if p.returncode or "Using KLU" not in p.stdout or "Error" in p.stdout + p.stderr:
        raise RuntimeError(p.stdout[-1000:] + p.stderr[-1000:])
    raw = (tmp / "values.txt").read_text().splitlines()
    if raw[0].split() != ["time", "v(a6)", "v(b6)", "i(va)", "i(vb)"]:
        raise ValueError(raw[0])
    rows = [tuple(map(float, row.split())) for row in raw[1:]]
    if (rows[0][0] != 0 or rows[-1][0] != 5e-9
            or any(len(row) != 5 or not all(map(math.isfinite, row)) for row in rows)
            or any(a[0] >= b[0] for a, b in zip(rows, rows[1:]))):
        raise ValueError("invalid reference samples")
    times, charges = [], []
    for col in (1, 2):
        crossings = []
        for a, b in zip(rows, rows[1:]):
            if (a[col] < .9) != (b[col] < .9):
                crossings.append(a[0] + (b[0] - a[0]) * (.9-a[col]) / (b[col]-a[col]))
        if len(crossings) != 2 or rows[0][col] > .001 or rows[-1][col] > .001:
            raise ValueError(f"unexpected chain {col} edges {crossings}")
        times.extend(crossings)
        charges.append(math.fsum((b[0] - a[0]) * (a[col+2] + b[col+2]) / 2
                                 for a, b in zip(rows, rows[1:])))
    if not (charges[1] < charges[0] < 0):
        raise ValueError(f"unexpected supply charge {charges}")
    return times, charges, len(rows), hashlib.sha256((tmp / "gold.cir").read_bytes()).hexdigest()


def score(predicted, gold):
    edge = max(abs(a-b) for a, b in zip(predicted[:4], gold[:4]))
    charge = abs(predicted[4] / gold[4] - 1)
    if not math.isfinite(edge + charge) or edge > LIMIT_S or charge > LIMIT_CHARGE_REL:
        raise ValueError(f"error {edge} s and {charge} relative charge, got {predicted} expected {gold}")
    return {"edge_error_s": edge, "relative_charge_error": charge}


def run(mirch, ngspice):
    refs = []
    for step in (1, .25):
        with tempfile.TemporaryDirectory() as tmp:
            ref = ng_reference(ngspice, Path(tmp), step)
            refs.append(ref)
            print(json.dumps(dict(engine="ngspice", maxstep_ps=step, crossings_s=ref[0],
                                  charges_C=ref[1], samples=ref[2], deck_sha256=ref[3])))
    for n in (2, 1_000_000, 1_000_000_000):
        coarse, gold = [times + [(n-1)*charges[0] + charges[1]]
                        for times, charges, _, _ in refs]
        score(coarse, gold)
        # Keep the selected indices distinct even at N=2.
        deck = (ROOT / "bank.cir").read_text().replace("Xbank[42]", "Xbank[0]").replace(
            "Xbank[999999]", f"Xbank[{n-1}]").replace(".include chain.inc", (ROOT / "chain.inc").read_text())
        for method in ("--logic", "--generic"):
            cmd = [mirch, method, "-", f"copies={n}", f"Xbank[{n-1}].tail=40f"]
            # Set a physical absolute floor explicitly. At a billion copies
            # the default branch-current tolerance can exhaust SDIRK steps.
            if method == "--generic":
                cmd.append("tran.atol=1e-6")
            p = subprocess.run(cmd, input=deck, text=True, timeout=30, capture_output=True)
            record = json.loads(p.stdout)
            if p.returncode or record["status"] != "ok" or record["stats"]["original_unknowns"] != 16:
                raise ValueError(f"{cmd} failed {record}")
            obs = [record["results"][key]["value"] for key in NAMES]
            print(json.dumps(dict(engine="mirch", method=method, copies=n, overrides=cmd[3:],
                                  deck_sha256=hashlib.sha256(deck.encode()).hexdigest(),
                                  **score(obs, gold), **record)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("ngspice", type=Path)
    args = parser.parse_args()
    run(args.mirch.resolve(), args.ngspice.resolve())
