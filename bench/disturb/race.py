"""Time whole quiet-bank scripts at matched error. See README.md for replay."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
import tempfile
from time import perf_counter_ns

from bank import LINKED, TRIALS
from check import HERE, LOCK, compile_tool, digest, reference, score


def assess(rows, truth, sequence):
    if [r["name"] for r in rows] != sequence:
        raise ValueError("missing or reordered cases")
    for row in rows:
        if "failure" in row:
            continue
        try:
            row["errors"] = score(row["answer"], truth[row["name"]])
            row["score"] = max(row["errors"].values())
            if row["score"] > 1:
                row["failure"] = "budget exceeded"
        except (ValueError, KeyError, TypeError) as e:
            row["failure"] = str(e)


def summaries(runs, jobs, reps):
    summary = []
    for engine, setting in jobs:
        group = [r for r in runs if (r["engine"],r["setting"]) == (engine,setting)]
        times = [r["ms"] for r in group]
        cases = [c for r in group for c in r["cases"]]
        failures = sum("failure" in c for c in cases)
        errors = [c["score"] for c in cases if "score" in c]
        summary.append(dict(engine=engine,setting=setting,failures=failures,
                            eligible=len(group) == reps and failures == 0,
                            worst=max(errors,default=None),median_ms=statistics.median(times),
                            min_ms=min(times),max_ms=max(times),
                            child_kib=max(r["peak_child_kib"] for r in group),
                            worker_kib=max(r["peak_worker_kib"] for r in group)))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch",type=Path)
    parser.add_argument("--ngspice",type=Path,required=True)
    parser.add_argument("--xyce",type=Path,help="required with --engines xyce")
    parser.add_argument("--revision",required=True,help="revision of the Mirch executable")
    parser.add_argument("--report",required=True,type=Path)
    parser.add_argument("--engines",nargs="+",choices=["disturb","generic","raw","measure","xyce"],
                        default=["disturb","generic","raw","measure"])
    parser.add_argument("--cases",nargs="+",choices=[t.name for t in [*TRIALS,*LINKED]])
    parser.add_argument("--reference-method",choices=["trap","gear"],default="trap",
                        help="independent ngspice check for non-standard cell counts")
    parser.add_argument("--cells",type=int,default=32)
    parser.add_argument("--reps",type=int,default=3)
    parser.add_argument("--mirch-grid",nargs="+",default=["5,1e-4","10,3e-3","100,1e-2"])
    parser.add_argument("--ng-grid",nargs="+",default=["5,1e-5","5,5e-8","20,1e-8"])
    parser.add_argument("--xyce-grid",nargs="+",default=["5,1e-4","20,1e-6","20,1e-5"])
    a = parser.parse_args()
    if "xyce" in a.engines and not a.xyce:
        parser.error("supply --xyce for Xyce measurements")
    if a.reps < 1 or a.cells < 8 or a.cells % 4:
        parser.error("need at least one repetition and a multiple of four cells >= 8")
    if a.report.exists():
        parser.error("choose a fresh report path")
    mirch = a.mirch.resolve(strict=True)
    ng = a.ngspice.resolve(strict=True)
    bank = {t.name: t for t in [*TRIALS, *LINKED]}
    trials = [bank[name] for name in a.cases] if a.cases else TRIALS
    seq = [t.name for t in trials]
    grids = dict(disturb=a.mirch_grid, generic=a.mirch_grid, raw=a.ng_grid,
                 measure=a.ng_grid, xyce=a.xyce_grid)
    jobs = [(e,g) for e in a.engines for g in grids[e]]
    if len(set(jobs)) != len(jobs):
        parser.error("duplicate engine or grid point")
    if digest(TRIALS,32) != LOCK:
        raise SystemExit("holdout digest changed")
    runs = []
    report = dict(revision=a.revision,cells=a.cells,sequence=seq,reps=a.reps,
                  digest=digest(trials,a.cells),python=platform.python_version(),
                  host=platform.system()+" "+platform.machine(),omp_threads=1,
                  affinity=sorted(os.sched_getaffinity(0)),runs=runs,
                  mirch_sha256=hashlib.sha256(mirch.read_bytes()).hexdigest(),
                  ngspice_sha256=hashlib.sha256(ng.read_bytes()).hexdigest())
    if a.xyce:
        report["xyce_launcher_sha256"] = hashlib.sha256(a.xyce.read_bytes()).hexdigest()
    with tempfile.TemporaryDirectory() as tmp:
        reducer = compile_tool("raw",Path(tmp))
        if a.cells == 32 and all(t in TRIALS for t in trials):
            saved = json.loads((HERE/"expected.json").read_text())
            truth = {name:saved[name] for name in seq}
        else:
            rk = compile_tool("reference",Path(tmp))
            checks = {}
            for t in trials:
                try:
                    checks[t.name] = reference(t,a.cells,rk,ng,a.reference_method)
                except (subprocess.TimeoutExpired, RuntimeError, ValueError) as e:
                    raise SystemExit(f"{t.name} reference failed on {a.cells} cells. "
                                     f"Replay --cases {t.name} --reference-method {a.reference_method}. {e}")
            truth = {name:ref["expected"] for name,ref in checks.items()}
            report["checks"] = checks
        report["truth"] = truth
        # Interleave full scripts. Selection, reference generation and scoring
        # are outside the clock, whereas each child generates its own decks.
        for repetition in range(a.reps):
            order = jobs.copy()
            random.Random(139+repetition).shuffle(order)
            for engine, setting in order:
                exe = mirch if engine in ("disturb","generic") else ng
                if engine == "xyce":
                    exe = a.xyce.resolve(strict=True)
                cmd = [sys.executable,HERE/"worker.py",engine,exe,reducer,str(a.cells),setting,*seq]
                start = perf_counter_ns()
                p = subprocess.run(cmd,capture_output=True,text=True,
                                   env={**os.environ,"OMP_NUM_THREADS":"1"})
                elapsed = (perf_counter_ns()-start)*1e-6
                if p.returncode:
                    raise SystemExit(f"worker crashed {engine} {setting} {p.stderr[-500:]}")
                row = json.loads(p.stdout)
                assess(row["cases"],truth,seq)
                runs.append(dict(engine=engine,setting=setting,repetition=repetition,ms=elapsed,**row))
    report["summary"] = summaries(runs,jobs,a.reps)
    failed = []
    for engine in a.engines:
        options = [s for s in report["summary"] if s["engine"] == engine and s["eligible"]]
        if not options:
            failed.append(engine)
            continue
        best = min(options,key=lambda s:s["median_ms"])
        print(f"{engine} {best['setting']} {best['median_ms']:.3f} ms worst {best['worst']:.5f}")
    with a.report.open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
        f.write("\n")
    if failed:
        raise SystemExit(f"No complete passing setting for {', '.join(failed)}. Inspect {a.report}")


if __name__ == "__main__":
    main()
