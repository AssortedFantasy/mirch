"""Independent holdout truth and acceptance criteria. Times in seconds except in RK4 traces."""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import tempfile

from bank import INTERIOR, TRIALS, build
from reference import rk4, simulate_ng

LOCK = "f39cc597a3866730c7429420808864c2ed4c71e8dad8a3a04ef655ffa6a7ae39"
LIMITS = {"peak": .001, "peak_time": 2e-12, "time": 1e-12, "return_time": 1e-12}
HERE = Path(__file__).resolve().parent


def digest(trials, count):
    h = sha256()
    for t in trials:
        deck, watch = build(t, count)
        h.update(t.name.encode() + b"\0" + deck.encode() + b"\0" + watch_text(watch).encode())
    return h.hexdigest()


def watch_text(watch):
    return "\n".join(watch) + "\n"


def score(answer, expected):
    if answer["status"] != expected["status"] or answer["node"] != expected["node"]:
        raise ValueError(f'expected {expected["status"]} on {expected["node"]}, '
                         f'got {answer["status"]} on {answer["node"]}')
    if answer["checked_nodes"] != expected["checked_nodes"]:
        raise ValueError("missing watches")
    if expected["status"] == "crossing" and not 0 <= answer["time"] < answer["return_time"] <= 700e-12:
        raise ValueError("glitch missing, reversed or outside the transient")
    if answer["status"] == "clear" and answer["peak"] >= .9:
        raise ValueError("clear result contradicts the peak")
    errors = {}
    for key, limit in LIMITS.items():
        if (key in expected) != (key in answer):
            raise ValueError(f"missing or spurious {key}")
        if key in expected:
            if type(answer[key]) not in (int,float) or not math.isfinite(answer[key]):
                raise ValueError(f"nonfinite {key}")
            errors[key] = abs(answer[key] - expected[key])/limit
    return errors


def verdict(rows):
    # Choose only after scoring every watched trajectory. The earliest
    # threshold arrival wins even if a later cell has a larger peak.
    winner = min(rows, key=lambda n: (0,rows[n].entry) if rows[n].pulses else (1,-rows[n].peak))
    z = rows[winner]
    result = dict(node=winner, status="crossing" if z.pulses else "clear",
                  peak=z.peak, peak_time=z.peak_time*1e-12, checked_nodes=len(rows))
    if z.pulses:
        result.update(time=z.entry*1e-12, return_time=z.recovery*1e-12)
    return result


def reconcile(fine, other):
    """Track empirical spread. A close race or near miss must survive refinement."""
    outcome = verdict(fine)
    winner_errors = score(verdict(other), outcome)
    if max(winner_errors.values()) > .2:
        raise ValueError(f"winner unstable under refinement {winner_errors}")
    max_dv = max_dt = 0.
    for name,z in fine.items():
        ref = other[name]
        if not all(math.isfinite(x) for x in [*vars(z).values(), *vars(ref).values()]):
            raise ValueError(f"nonfinite reference at {name}")
        if z.pulses != ref.pulses or abs(z.start-ref.start) > 1e-6:
            raise ValueError(f"reference disagreement on {name}")
        dv = abs(z.peak - ref.peak)
        if abs(z.peak - .9) <= 4*dv:
            raise ValueError(f"threshold unresolved at {name}")
        max_dv = max(max_dv,dv)
        max_dt = max(max_dt,abs(z.entry - ref.entry),abs(z.recovery - ref.recovery))
    if max_dv > .2e-3 or max_dt > .2:
        raise ValueError(f"reference spread {max_dv} V {max_dt} ps")
    if outcome["status"] == "clear":
        ordered = sorted((z.peak for z in fine.values()), reverse=True)
        if ordered[0] - ordered[1] <= 4*max_dv:
            raise ValueError("peak identity unresolved")
    else:
        starts = sorted(z.entry for z in fine.values() if z.pulses)
        if len(starts) > 1 and starts[1] - starts[0] <= 4*max_dt:
            raise ValueError("arrival order unresolved")
    return dict(winner_errors=winner_errors, all_peak_spread_v=max_dv, all_edge_spread_ps=max_dt)


def reference(trial, count, rk, ng, method="trap"):
    deck, watch = build(trial,count)
    step = .005 if trial.name in ("graze", "near_miss") or trial in INTERIOR else .025
    fine = rk4(deck,watch,rk,step)
    coarse, ng_step, ng_tol = (.01,.01,1e-8) if trial in INTERIOR else (.05,.1,1e-7)
    trials = {f"rk4_{round(1000*coarse)}fs": rk4(deck,watch,rk,coarse),
              f"ng_{method}_{round(1000*ng_step)}fs": simulate_ng(deck,watch,ng,ng_step,ng_tol,method)}
    checks = {name:reconcile(fine,alt) for name,alt in trials.items()}
    return dict(expected=verdict(fine), reference_step_ps=step, checks=checks,
                watched={n:asdict(x) for n,x in fine.items()})


def compile_tool(name, root):
    output = root / name
    subprocess.run(["g++","-O3","-std=c++20", HERE / f"{name}.cpp", "-o", output],check=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path, nargs="?")
    parser.add_argument("--ngspice", type=Path, help="also regenerate and cross-check reference")
    parser.add_argument("--refresh", type=Path, help="write regenerated reference to this new path")
    args = parser.parse_args()
    if digest(TRIALS,32) != LOCK:
        raise SystemExit("Holdout deck digest changed")
    if args.refresh and not args.ngspice:
        parser.error("--refresh requires --ngspice")
    if not args.mirch and not args.ngspice:
        parser.error("give a simulator or --ngspice for reference checks")
    baseline = {} if args.refresh else json.loads((HERE / "expected.json").read_text())
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        if args.ngspice:
            rk = compile_tool("reference", root)
        for trial in [*TRIALS, *INTERIOR]:
            name = trial.name
            count = 8 if trial in INTERIOR else 32
            if args.ngspice:
                result = reference(trial,count,rk,args.ngspice.resolve())
                if args.refresh:
                    baseline[name] = result["expected"]
                elif max(score(result["expected"],baseline[name]).values()) > .2:
                    raise SystemExit(f"{name} reference moved")
            if not args.mirch:
                continue
            deck,watch = build(trial,count)
            (root / "bank").write_text(deck)
            (root / "watch").write_text(watch_text(watch))
            run = subprocess.run([args.mirch.resolve(),"--disturb","0.9","--watch","watch","bank"],
                                 cwd=root, text=True, capture_output=True, timeout=60)
            try:
                row = json.loads(run.stdout)
                if run.returncode or row["status"] != "ok" or row["solve"] != "ok":
                    raise ValueError(run.stderr[:240])
                errors = score(row["disturb"],baseline[name])
                if max(errors.values()) > 1:
                    raise ValueError(f"normalized errors {errors}")
            except (ValueError, KeyError, TypeError) as exc:
                raise SystemExit(f"{name} {exc}. Replay with python3 bench/disturb/check.py {args.mirch}")
    if args.refresh:
        with args.refresh.open("x") as f:
            json.dump(baseline,f,indent=2,allow_nan=False)
            f.write("\n")


if __name__ == "__main__":
    main()
