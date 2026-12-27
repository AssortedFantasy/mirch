"""Exploratory cold DC comparison. Run with MIRCH NGSPICE XYCE [repetitions]."""

import json
from pathlib import Path
import os
import re
import resource
import subprocess
import sys
import tempfile
import time

from check import chain


def worker(engine, exe, n):
    raw = chain(n, 0, 0.04)
    flags = []
    if engine == "mirch":
        deck = raw
    else:
        devices = raw.partition(".op")[0].replace("lambda=0.04", "lambda=0.04 is=1e-30")
        probes = [f"v(n{i})" for i in range(1, n+1)]
        deck = "Static CMOS chain\n"
        if engine == "ngspice":
            flags = ["-n", "-b"]
            deck += ".option klu gmin=1e-20 reltol=1e-5 abstol=1e-15 vntol=1e-9\n"
            deck += devices + ".control\nop\nset numdgt=17\n"
            for k in range(0, n, 32):
                deck += "print " + " ".join(probes[k:k+32]) + "\n"
            deck += ".endc\n"
        else:
            deck += ".options device gmin=1e-20\n" + devices
            deck += ".op\n.print dc format=csv precision=17 " + " ".join(probes) + "\n"
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "test.cir"
        path.write_text(deck + ".end\n")
        proc = subprocess.run([exe, *flags, path.name], text=True, capture_output=True, cwd=tmp,
                              env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=15)
        if proc.returncode:
            raise ValueError(proc.stderr[-500:] + proc.stdout[-500:])
        if engine == "mirch":
            data = json.loads(proc.stdout)
            if data["status"] != "ok":
                raise ValueError(data["status"])
            rows = [data["results"][f"v{i}"]["value"] for i in range(1, n+1)]
        elif engine == "ngspice":
            if "Using KLU" not in proc.stdout or "Error" in proc.stderr:
                raise ValueError(proc.stderr)
            found = dict(re.findall(r"^(v\(n\d+\)) = (\S+)$", proc.stdout, re.M))
            rows = [float(found[x]) for x in probes]
        else:
            names, values = path.with_suffix(".cir.csv").read_text().lower().splitlines()
            if names.split(",") != probes:
                raise ValueError("Xyce probe order")
            rows = list(map(float, values.split(",")))
        print(json.dumps([resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss, rows],
                         allow_nan=False))


def main(args):
    engines = list(zip(["mirch", "ngspice", "xyce"], args[:3], strict=True))
    failed = False
    for i in range(int(args[3]) if len(args) > 3 else 3):
        for engine, exe in engines[i%3:] + engines[:i%3]:
            n = 1024
            start = time.perf_counter_ns()
            proc = subprocess.run([sys.executable, __file__, "--worker", engine, exe, str(n)],
                                  text=True, capture_output=True)
            row = dict(engine=engine, trial=i, stages=n)
            if proc.returncode:
                row.update(status="failed", detail=proc.stderr[-500:])
            else:
                peak, values = json.loads(proc.stdout)
                elapsed = time.perf_counter_ns() - start
                worst = max(abs(v - (0 if j%2 else 1.8)) for j, v in enumerate(values))
                row.update(peak_child_kib=peak, ns=elapsed, max_error_v=worst,
                           status="ok" if len(values) == n and worst <= 1e-6 else "wrong")
            failed |= row["status"] != "ok"
            print(json.dumps(row), flush=True)
    return int(failed)


if __name__ == "__main__":
    if sys.argv[1] == "--worker":
        worker(sys.argv[2], str(Path(sys.argv[3]).resolve()), int(sys.argv[4]))
    else:
        sys.exit(main(sys.argv[1:]))
