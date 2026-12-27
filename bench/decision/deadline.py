"""Two solvers can agree to less than an attosecond and miss the deadline sign."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import ngspice_executable

from verify import ROOT, cell, ngspice, require


LIMIT = 1.16892894e-9
BASE = "Mp6.w=3u"


def compare(binary, *options):
    cmd = [sys.executable, ROOT / "tools/decision.py", ROOT / "examples/cell/chain.cir",
           "--json", "--mirch", binary, "--vary", "Mp6.w", "3u", "4u",
           "--at-most", "t50", "1.16892894ns", "--energy", "charge", "Vdd", "1aJ", *options]
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=60)
    require(proc.returncode in (0, 1), f"compare failed {proc.stderr}")
    result = json.loads(proc.stdout)
    require(result["status"] in ("preferred", "inconclusive") and result["winner"] in (None, BASE),
            f"unexpected decision {result['status']} {result['winner']}")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    p.add_argument("--ngspice", type=Path, help="override the ngspice 47 executable")
    p.add_argument("--report", type=Path)
    p.add_argument("--show", action="store_true")
    args = p.parse_args()
    args.ngspice = ngspice_executable(p, args.ngspice)
    suite = [cell.Case(stages=6)]
    data = dict(executables={str(binary): hashlib.sha256(binary.read_bytes()).hexdigest()
                             for binary in (args.mirch, args.ngspice)}, limit=LIMIT)
    slack = {}
    reference = {}
    with tempfile.TemporaryDirectory() as name:
        for fs in (100, 50, 25, 12.5, 6.25):
            row, = ngspice(args.ngspice.absolute(), suite, fs/1000, Path(name), p_width=3)
            reference[fs] = row
            slack[f"ngspice {fs} fs"] = LIMIT - row["t50"]
        wider, = ngspice(args.ngspice.absolute(), suite, .025, Path(name), p_width=4)
    data["ngspice"] = dict(narrow=reference, wide_25fs=wider)
    # The finest two ngspice grids must agree with margin to spare.
    narrow = reference[6.25]
    require(LIMIT - narrow["t50"] > 4 * abs(narrow["t50"] - reference[12.5]["t50"]),
            "refined ngspice cannot distinguish the deadline")
    require(wider["t50"] < LIMIT and -1.8 * (wider["charge"] - reference[25]["charge"]) > 30e-18,
            "wider PMOS failed timing or did not incur the expected energy cost")
    for mode, options in (("auto", ()), ("generic", ("--generic", "--all"))):
        report = compare(args.mirch, *options)
        data[mode] = report
        series = report["history"][BASE]
        slack[mode + " first"] = LIMIT - series[0]["values"]["t50"]
        slack[mode + " last"] = LIMIT - series[-1]["values"]["t50"]
        if mode == "generic":
            require(report["winner"] == BASE, "uniform general refinement did not settle the decision")
            require(abs(series[-1]["values"]["t50"] - narrow["t50"]) < 5e-18,
                    "general refinement differs from ngspice by more than 5 as")
    data["slack"] = slack
    if args.show:
        for label, value in slack.items():
            print(f"{label:18} {value*1e18:+.4f} as")
        print("automatic", data["auto"]["status"], data["auto"]["winner"])
    if args.report:
        args.report.write_text(json.dumps(data, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
