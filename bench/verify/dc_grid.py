"""Compare two builds on a compiled EKV family, including deck and JSON handling."""
import argparse
import json
from pathlib import Path
import resource
import statistics
import subprocess
import tempfile
import time

FAMILY = Path(__file__).resolve().parents[2] / "tests/dc/family.cir"


def run(exe, case, folder):
    start = time.perf_counter()
    deck = FAMILY.read_text().replace(".model mn nmos (level=1 vto=.45 kp=1m lambda=.04)",
                                      ".model mn ekvn gamma=0 kp=200u cox=0")
    assert ".model mn ekvn" in deck
    Path(folder, "pair.cir").write_text(deck)
    requests = ["base pair.cir"]
    if case == "sweep":
        requests += [f"v{k} - Vref.dc={k/20}" for k in range(15, 27)]
    if case == "topology":
        Path(folder, "leak.cir").write_text(deck.replace("Rtail s 0 200", "Rtail s 0 200\nRleak d s 10k"))
        requests.append("leak leak.cir")
    proc = subprocess.run([exe, "--stream", "--reuse"], cwd=folder, text=True, capture_output=True,
                          input="\n".join(requests)+"\n", timeout=30)
    if proc.returncode:
        raise RuntimeError(f"{exe} {case} failed: {proc.stderr[:512]}")
    worst = 0
    answers = []
    for request, line in zip(requests, proc.stdout.splitlines(), strict=True):
        row = json.loads(line)
        assert row["case"] == request.split()[0] and row["status"] == "ok"
        pts = row["sweep"]["points"]
        assert len(pts) == 175
        for n,p in enumerate(pts):
            d, g = p["value"], p["outer_value"]
            assert abs(d-(n % 25)/20) < 1e-15 and abs(g-(n // 25)/5) < 1e-15
            r = p["results"]
            s, i, j = (r[k]["value"] for k in ("source","drain","reference"))
            leak = (d-s)/10000 if row["case"] == "leak" else 0
            worst = max(worst, abs(s/200 - i - j - leak))
            answers.append((s,i,j))
    assert worst < 1e-14, (case,exe,worst)
    return time.perf_counter()-start, answers, worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--repeat", type=int, default=5)
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    builds = [args.before.resolve(), args.after.resolve()]
    with tempfile.TemporaryDirectory() as folder:
        for case in ("cold", "sweep", "topology"):
            times = [[],[]]
            worst = 0
            for repeat in range(args.repeat):
                values = [None, None]
                for k in ([1,0] if repeat % 2 else [0,1]):
                    elapsed, answers, balance = run(builds[k],case,folder)
                    times[k].append(elapsed)
                    worst = max(worst,balance)
                    values[k] = answers
                for i,(a,b) in enumerate(zip(*values, strict=True)):
                    if a != b:
                        raise AssertionError(f"{case} point {i+1} changed from {a} to {b}")
            print(json.dumps(dict(case=case, points=len(answers), seconds=times,
                                  median_seconds=list(map(statistics.median,times)),
                                  worst_balance_A=worst,
                                  max_child_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


if __name__ == "__main__":
    main()
