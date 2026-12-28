"""Cross-check a symmetric 6T root with opposite tiny current kicks."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from models.osdi.build107 import MODULE

DECK = Path(__file__).with_suffix(".cir")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", type=Path, help="trusted ASAP7 --all-corners kit with process.osdi")
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--bdf", action="store_true",
                        help="force projected BDF for both signs and step limits")
    args = parser.parse_args()
    kit = args.process.resolve()
    if sha256((kit / "process.osdi").read_bytes()).hexdigest() != MODULE:
        raise ValueError("expected the pinned CMG 107 module")

    def solve(deck):
        proc = subprocess.run([args.mirch, "--osdi", kit / "process.osdi", "-"],
                              input=deck, capture_output=True, text=True, timeout=30)
        if not proc.stdout:
            raise ValueError(proc.stderr)
        data = json.loads(proc.stdout)
        if proc.returncode or data["status"] != "ok":
            raise ValueError(data.get("error", proc.stderr))
        return data, {name: result["value"] for name, result in data["results"].items()}

    for corner, rail in (("tt", .7), ("ss", .63), ("ff", .77)):
        ac = DECK.read_text().replace('process.lib" tt', f'{kit}/process.lib" {corner}')
        ac = ac.replace("rail=.7", f"rail={rail}")
        row, z = solve(ac)
        if row["stability"]["status"] != "unstable":
            raise ValueError(f"{corner} symmetric root: {row['stability']}")
        # If the differential admittance is dominated by G + j w C,
        # -G/C = w Re(Z)/Im(Z). Test this separate one-pole hypothesis
        # in the nonlinear transient after the initial kick has ended.
        estimate = math.tau * 1e9 * z["zr"] / z["zi"]
        rates = []
        for step in ("50f", "5f"):
            for sign in (-1, 1):
                tran = ac.split("Iseed")[0] + f"""Iseed qb q pwl(0 0 .1p {sign}n .2p 0)
.tran to=5p maxstep={step} rtol=1e-8 atol=1e-12
.measure d1 v(q,qb) at=1p
.measure d5 v(q,qb) at=5p
.end
"""
                if args.bdf:
                    tran = tran.replace(".tran ", ".tran method=bdf ")
                result, d = solve(tran)
                if args.bdf and result["stats"]["method"] != "bdf":
                    raise ValueError("the explicit BDF retention run changed methods")
                if not 0 < sign*d["d1"] < sign*d["d5"]:
                    raise ValueError(f"{corner} {step} {sign} nA did not regenerate: {d}")
                rate = math.log(d["d5"]/d["d1"]) / 4e-12
                if not math.isclose(rate, estimate, rel_tol=1e-5):
                    raise ValueError(f"{corner} {step} {sign} nA: {rate:g} vs {estimate:g} /s")
                rates.append(rate)
        print(json.dumps(dict(corner=corner, rail_V=rail, estimate_per_s=estimate,
                              transient_min_per_s=min(rates), transient_max_per_s=max(rates))))


if __name__ == "__main__":
    main()
