"""One timed invocation, including generation, simulation and result consumption."""
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import time

from bank import LINKED, TRIALS, build
from reference import ngdeck


def request_measures(data, watch):
    measures = []
    for i, node in enumerate(watch):
        # Do not give ngspice any initial rail or direction hint.
        for tag, op in [("a", f"find v({node}) at=0"), ("b", f"min v({node})"),
                        ("c", f"max v({node})"), ("d", f"when v({node})=0.9 cross=1"),
                        ("e", f"when v({node})=0.9 cross=2")]:
            measures.append(f".measure tran {tag}{i} {op}\n")
    return data.replace(".end\n", "".join(measures) + ".end\n")


def measurements(proc, watch, xyce):
    # Only explicit missing-crossing diagnostics count as an absent event.
    if xyce:
        text = proc.stdout.lower().replace("at time = ", "at= ")
        endpoints = re.findall(r"measure end time=\s+(\S+)", text)
        if len(endpoints) != 4*len(watch) or any(float(x) != 700e-12 for x in endpoints):
            raise ValueError("Xyce incomplete measurement interval")
        # Xyce caps warning counts. FAILED is meaningful here only when
        # both crossings are absent and extrema confirm no threshold hit.
        misses = set(re.findall(r"^([de]\d+) = failed$", text, re.M))
    else:
        text = proc.stdout
        misses = set(re.findall(r"Error: measure\s+([de]\d+)\s+when\(WHEN\) : out of interval",
                                proc.stderr))
    values = {key:(float(v),float(t or 0)) for key,v,t in re.findall(
        r"^([a-e]\d+)\s+=\s*(\S+)(?:[ \t]+at=\s*(\S+))?", text, re.M) if v != "failed"}
    for i,node in enumerate(watch):
        start = values[f"a{i}"][0]
        high = start > .9
        extreme, at = values[("b" if high else "c")+str(i)]
        if not all(map(math.isfinite, (start,extreme,at))):
            raise ValueError("nonfinite ngspice result")
        peak = start-extreme if high else extreme-start
        hits = [(-1 if k in misses else values[k][0]) for k in (f"d{i}",f"e{i}")]
        if hits[0] < 0 and (hits[1] >= 0 or (extreme <= .9 if high else extreme >= .9)):
            raise ValueError(f"missing crossing contradicted by extremum at {node}")
        if hits[0] >= 0 and hits[1] <= hits[0]:
            raise ValueError(f"missing or reversed return at {node}")
        yield node,peak,at,*hits


def winner(rows, watch):
    best = None
    seen = set()
    for node,peak,at,first,back in rows:
        if node in seen or not all(map(math.isfinite,(peak,at,first,back))):
            raise ValueError("invalid ngspice measurement")
        seen.add(node)
        rank = (0,first) if first >= 0 else (1,-peak)
        if best is None or rank < best:
            best = rank
            result = dict(node=node, status="clear", peak=peak, peak_time=at, checked_nodes=len(watch))
            if first >= 0:
                result.update(status="crossing",time=first,return_time=back)
    if seen != set(watch):
        raise ValueError("ngspice did not measure all nodes")
    return result


def run(engine, exe, reducer, count, setting, names):
    fields = setting.split(",")
    step, tol = map(float,fields[:2])
    if len(fields) > 2 and not (engine in ("raw","measure") and fields[2:] == ["gear"]):
        raise ValueError("use step,tol or step,tol,gear for ngspice")
    method = "gear" if len(fields) == 3 else "trap"
    trials = {trial.name:trial for trial in [*TRIALS, *LINKED]}
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name in names:
            start = time.perf_counter_ns()
            data, watch = build(trials[name],count,step,tol)
            if engine in ("disturb","generic"):
                wf = "\n".join(watch) + "\n"
                (folder/"watch").write_text(wf)
                cmd = [exe,"--disturb","0.9","--watch","watch"]
                if engine == "generic":
                    cmd.append("--generic")
            else:
                data, _ = ngdeck(data,watch,step,tol,method)
                cmd = [exe,"-n","-b"]
                if engine == "xyce":
                    data = re.sub(r"^\.save .*\n", "", data, flags=re.M)
                    data = re.sub(r"^\.option klu .*", f".options timeint reltol={tol} abstol=1e-10"
                                  "\n.options device gmin=1e-20", data, flags=re.M)
                    cmd = [exe]
                if engine in ("measure","xyce"):
                    data = request_measures(data,watch)
                else:
                    (folder/"out.raw").unlink(missing_ok=True)
                    cmd.extend(["-r","out.raw"])
            cmd.append("bank.cir")
            (folder/"bank.cir").write_text(data)
            row = dict(name=name, command=cmd[1:], input_sha256=sha256(data.encode()).hexdigest(),
                       watch_sha256=sha256(("\n".join(watch)+"\n").encode()).hexdigest())
            try:
                proc = subprocess.run(cmd,text=True,capture_output=True,timeout=120,cwd=tmp)
                if proc.returncode:
                    raise ValueError(f"exit {proc.returncode} {proc.stderr[:240]}")
                if engine in ("disturb","generic"):
                    info = json.loads(proc.stdout)
                    if info["solve"] != "ok" or info["status"] != "ok":
                        raise ValueError(f"bad status {info['status']}")
                    row.update(answer=info["disturb"],stats=info["stats"])
                else:
                    if engine != "xyce" and "Using KLU" not in proc.stdout:
                        raise ValueError("missing KLU solver")
                    if engine in ("measure","xyce"):
                        rows = measurements(proc, watch, engine == "xyce")
                    else:
                        raw = subprocess.run([reducer,"out.raw"],cwd=tmp,text=True,
                                             capture_output=True,check=True,timeout=60)
                        rows = ((x,*map(float,values)) for x,*values in
                                (line.split() for line in raw.stdout.splitlines()))
                    row["answer"] = winner(rows,watch)
            except (subprocess.SubprocessError, OSError, KeyError, ValueError, TypeError) as e:
                row["failure"] = str(e)[:320]
            row["ms"] = (time.perf_counter_ns()-start)*1e-6
            results.append(row)
    return dict(cases=results, peak_child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                peak_worker_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    engine,exe,reducer,count,setting,*names = sys.argv[1:]
    print(json.dumps(run(engine,exe,reducer,int(count),setting,names),allow_nan=False))
