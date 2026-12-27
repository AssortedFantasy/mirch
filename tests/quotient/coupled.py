"""Time a finite rail with a disturbed receiver and irregular mutual capacitances."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import tempfile
import time


def fabric(count):
    deck = ["V1 in 0 pwl(0 0 100p 1)", "Rfeed in bus 1", "Istrike 0 q0 pwl(0 0 100p 500u)"]
    for i in range(count):
        # Flip the drawing orientation of every other resistor.
        ends = f"bus q{i}" if i % 2 else f"q{i} bus"
        deck.extend([f"R{i} {ends} 1k", f"C{i} q{i} 0 1p"])
        if i:
            deck.append(f"Cmut{i} q{i} q0 2f")
        if i > 1:
            deck.append(f"Clink{i} q{i-1} q{i} {7+i%11}f")
    deck.extend([".tran to=2n rtol=1e-4 maxstep=50p",
                 ".measure hit v(q0) at=2n",
                 f".measure end v(q{count-1}) at=2n",
                 f".measure diff v(q0,q{count//2}) at=2n",
                 ".measure supply i(V1) at=2n",
                 ".measure charge i(V1) integral"])
    return "\n".join(deck) + "\n"


def split_capacitor(deck):
    # The physical sum is unchanged. Counting identical devices misses
    # this equivalence between one 2 fF and two 1 fF branches.
    return deck.replace("Cmut1 q1 q0 2f", "Cmut1 q1 q0 1f\nCmore q1 q0 1f")


def analytic(n, feed=1.):
    # The mean and center-minus-leaf modes separate exactly. All leaf-to-leaf
    # couplings are unexcited, regardless of their pattern or magnitude.
    rise, t = 100e-12, 2e-9

    def response(tau):
        return 1 + math.expm1(-rise/tau) * tau/rise * math.exp((rise-t)/tau)

    rt = 1000 + n*feed
    tau = rt * 1e-12
    scale = 1 + rt * 500e-6/n
    mean = scale * response(tau)
    diff = .5 * response(1000 * (1e-12 + n*2e-15))
    return dict(hit=mean + (n-1)*diff/n, end=mean - diff/n, diff=diff,
                supply=(mean-1)*n/rt, charge=n/rt*((scale-1)*(t-rise/2) - tau*mean))


def errors(actual, expected):
    # 50 uV at each voltage and 100 ppm on signed current and charge.
    return {key: abs(actual[key]-ref)/(abs(ref)*1e-4 if key in ('supply','charge') else 50e-6)
            for key, ref in expected.items()}


def script(binary, mode, n, task):
    # One fresh worker and executable per script. An edit after the sweep
    # also changes the number of electrical nodes and coupling branches.
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)/"base.cir"
        deck = fabric(n)
        if task == "split":
            deck = split_capacitor(deck)
        if task == "near":
            # The parallel combination is still 1 kOhm. The mantissas
            # of its two resistances differ from the original one.
            deck = deck.replace("R1 bus q1 1k", "R1 bus q1 1.5k\nRmore bus q1 3k")
        base.write_text(deck)
        cases = [('base', n, 1)]
        if task in ("cold", "split", "near"):
            args, data = [base.name], None
        else:
            args = ["--stream", "--reuse"]
            data = f"base {base.name}\n"
            if task == "edit":
                (Path(tmp)/"edit.cir").write_text(fabric(n+1))
                data += f"edit edit.cir\nundo {base.name}\n"
                cases.extend([("edit", n+1, 1), ("undo", n, 1)])
            else:
                data += "light - Rfeed.r=.5\nheavy - Rfeed.r=4\nundo -\n"
                cases.extend([("light", n, .5), ("heavy", n, 4), ("undo", n, 1)])
        p = subprocess.run([binary, mode, *args], cwd=tmp, input=data, text=True,
                           capture_output=True, timeout=120)
        rows = [json.loads(line) for line in p.stdout.splitlines()]
        if p.returncode or len(rows) != len(cases):
            raise ValueError((p.returncode, p.stderr[:300], p.stdout[-300:]))
        measurements = []
        for row, (tag,count,feed) in zip(rows,cases):
            if (row["status"] != "ok" or row["solve"] != "ok"
                    or (data and row["case"] != tag)):
                raise ValueError(row)
            values = {k: v["value"] for k,v in row["results"].items()}
            ref = analytic(count,feed)
            if set(values) != set(ref) or not all(map(math.isfinite, values.values())):
                raise ValueError(values)
            measurements.append(dict(tag=tag, values=values, errors=errors(values,ref),
                                     stats=row["stats"]))
        print(json.dumps(dict(rows=measurements,
                              rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--before", type=Path, help="also run --fold on this baseline binary")
    parser.add_argument("--count", type=int, default=256)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    if args.count < 4 or args.repeat < 1:
        parser.error("use at least four receivers and one repeat")
    modes = {"fold": (args.mirch, "--fold"), "generic": (args.mirch, "--generic")}
    if args.before:
        modes["before"] = (args.before, "--fold")
    report = dict(count=args.count, repeat=args.repeat, runs=[],
                  binaries={k: hashlib.sha256(p.read_bytes()).hexdigest() for k,(p,_) in modes.items()})
    failed = False
    for task in ["cold", "sweep", "edit", "split", "near"]:
        order = list(modes)
        for k in range(args.repeat):
            for key in order:
                binary, mode = modes[key]
                run = dict(task=task, engine=key, repeat=k)
                cmd = [sys.executable, __file__, "worker", str(binary.resolve()), mode,
                       str(args.count), task]
                start = time.perf_counter_ns()
                p = subprocess.run(cmd, text=True, capture_output=True)
                run["ns"] = time.perf_counter_ns() - start
                if p.returncode:
                    run["failure"] = p.stderr[-500:]
                else:
                    run.update(json.loads(p.stdout))
                    run["worst"] = max(e for r in run["rows"] for e in r["errors"].values())
                    if run["worst"] > 1:
                        run["failure"] = f'accuracy budget exceeded by factor {run["worst"]:.5g}'
                report["runs"].append(run)
            order = order[1:] + order[:1]
        for key in modes:
            rows = [r for r in report["runs"] if r["task"] == task and r["engine"] == key]
            failures = [r["failure"] for r in rows if "failure" in r]
            if failures:
                print(task, key, failures[0], file=sys.stderr)
                failed = True
            else:
                ms = [r["ns"]/1e6 for r in rows]
                print(f"{task:6} {key:7} {statistics.median(ms):8.2f} ms "
                      f"[{min(ms):.2f},{max(ms):.2f}] {max(r['rss_kib'] for r in rows)} KiB "
                      f"worst {max(r['worst'] for r in rows):.4g}")
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    return int(failed)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "worker":
        script(*sys.argv[2:4], int(sys.argv[4]), sys.argv[5])
    else:
        sys.exit(main())
