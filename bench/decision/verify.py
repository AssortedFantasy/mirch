"""Check the close inverter pair against fixed-grid RK4 and ngspice 47."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import ngspice_executable

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "bench" / "cell"))
import check as cell


def require(ok, message):
    if not ok:
        raise ValueError(message)


def ngspice(binary, suite, step, tmp, *, p_width=None):
    values = []
    for case in suite:
        deck = cell.deck(case, True, step, 1e-7).replace(".control\nrun\n.endc\n", "")
        if p_width is not None:
            nominal = "Mp6 x6 x5 vdd vdd pmod w=1.7u"
            require(deck.count(nominal) == 1, "expected one nominal PMOS at stage six")
            deck = deck.replace(nominal, f"Mp6 x6 x5 vdd vdd pmod w={p_width}u")
        (tmp / "cell.cir").write_text(deck)
        env = dict(PATH="/usr/bin:/bin", HOME=str(tmp), LC_ALL="C",
                   NGSPICE_MEAS_PRECISION="16", OMP_NUM_THREADS="1")
        proc = subprocess.run([binary, "-n", "-b", "cell.cir"], cwd=tmp, text=True, env=env,
                              capture_output=True, timeout=30)
        require(not proc.returncode, f"ngspice failed {proc.stderr[-400:]}")
        values.append(cell.decode_ng(case, proc.stdout))
    return values


def change(rows):
    a, b = rows
    return [(b["t50"] - a["t50"]) * 1e15, -1.8 * (b["charge"] - a["charge"]) * 1e18]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    p.add_argument("--ngspice", type=Path, help="override the ngspice 47 executable")
    p.add_argument("--report", type=Path)
    p.add_argument("--generic", action="store_true", help="replay the general transient path")
    p.add_argument("--show", action="store_true")
    args = p.parse_args()
    args.ngspice = ngspice_executable(p, args.ngspice)
    mode = ["--generic"] if args.generic else []
    plan = json.loads((HERE / "chain.json").read_text())
    suite = [cell.Case(stages=6, load=c) for c in (10.185, 10.186)]
    runs = {}
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name)
        exe = tmp / "rk4"
        subprocess.run(["c++", "-O3", "-std=c++20", ROOT / "bench/cell/reference.cpp", "-o", exe],
                       check=True)
        for resolution in (20, 40):
            runs[f"rk4_{1000//resolution}fs"] = cell.reference(suite, resolution, exe)
        for step in (.1, .05):
            runs[f"ngspice_{round(step*1000)}fs"] = ngspice(args.ngspice.absolute(), suite, step, tmp)
    gold = runs["rk4_25fs"]
    baseline = change(gold)
    require(baseline[0] > .2 and baseline[1] > 1, f"unexpected reference {baseline}")
    for tag, values in runs.items():
        delta = change(values)
        require(abs(delta[0]-baseline[0]) < .005 and abs(delta[1]-baseline[1]) < .001,
                f"{tag} disagrees with refined RK4, observed {delta}, expected {baseline}")

    for key, level in [("coarse", plan["levels"][0]), ("fine", plan["levels"][-1])]:
        overrides = [f"tran.{k}={v}" for k, v in level.items()]
        runs[key] = []
        for case in suite:
            cmd = [args.mirch, *mode, HERE / plan["deck"], f"C6.c={case.load}f", *overrides]
            row = json.loads(subprocess.check_output(cmd, text=True, timeout=15))
            runs[key].append(cell.decode_mirch(case, "default", row))

    # For a monotone transition on these unilateral level 1 stages, net
    # delivered energy changes by at most Vdd² ΔC. See README for the argument.
    bound = 1.8**2 * .001 * 1e3  # aJ for 0.001 fF
    for tag, rows in runs.items():
        if tag != "coarse":
            dt, de = change(rows)
            require(dt >= 0 and 0 <= de <= bound, f"{tag} violates the physical ordering")
    scores = {}
    for tag, values in runs.items():
        scores[tag] = [cell.errors(c, value, ref) for c, value, ref in zip(suite, values, gold)]
        worst = max(score for case in scores[tag] for score in case.values())
        require(math.isfinite(worst) and worst <= 1, f"{tag} scalar failure {scores[tag]}")
        if args.show:
            dt, de = change(values)
            print(f"{tag:15} {dt:+.6f} fs  {de:+.6f} aJ  worst fraction {worst:.6g}")

    cmd = [sys.executable, ROOT / "tools/decision.py", HERE / "chain.json", "--mirch", args.mirch, *mode]
    report = json.loads(subprocess.check_output(cmd, text=True, timeout=30))
    require(report["winner"] == "lighter", "failed to recover the ranking")
    require(report["solves"] < report["full_solves"], "nothing retired early")
    for key, reference, tolerance, factor in zip(("t50", "energy"), baseline, (.005, .001), (1e15, 1e18)):
        result = report["comparisons"]["heavier"]["goals"][key]
        require(result["verdict"] == "favored" and abs(factor*result["gain"] - reference) < tolerance,
                f"{key} gain disagrees with RK4 or decision was inconclusive")
    if args.report:
        data = dict(values=runs, scores=scores, decision=report, executables={
            str(binary): hashlib.sha256(binary.read_bytes()).hexdigest()
            for binary in (args.mirch, args.ngspice)
        })
        args.report.write_text(json.dumps(data, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
