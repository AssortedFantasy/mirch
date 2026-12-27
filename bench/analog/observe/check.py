"""Independent pulse formulas and proof replay, including observational invariance."""
import argparse
import csv
from copy import deepcopy
import json
import math
from pathlib import Path
import subprocess
import tempfile

from pulse import evaluate

HERE = Path(__file__).resolve().parent


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def check_window(bounds, value):
    require(bounds[0] <= value <= bounds[1], (bounds, value))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver",type=Path,default=Path("out/trajectory"))
    parser.add_argument("--mirch",type=Path,default=Path("out/mirch"))
    args = parser.parse_args()

    def capture(text):
        raw = subprocess.check_output([args.solver,"-"],input=text,text=True,timeout=10)
        return [json.loads(line) for line in raw.splitlines()]

    def read(data,depth=1):
        return evaluate(iter(deepcopy(data)),depth)["probes"]

    def check_csv(name,deck,data):
        with tempfile.TemporaryDirectory() as folder:
            trace = Path(folder)/"points.csv"
            result = subprocess.run([args.mirch,"--generic","--trace",trace,"-"],
                                    input=deck,text=True,capture_output=True,timeout=10)
            require(result.returncode == 1 and json.loads(result.stdout)["solve"] == "ok",
                    (name,result.stdout,result.stderr))
            with trace.open() as f:
                rows = [list(map(float,row)) for row in list(csv.reader(f))[1:]]
            require(rows == [[x["t"],*x["x"]] for x in data[2:-1]],name+" trace disagreed")

    for name in ["hidden","alias","driven"]:
        deck = (HERE/f"{name}.cir").read_text()
        data = capture(deck)
        case = "pulse" if name == "driven" else "hit"
        trial = read(data)
        evidence = trial[case]["physical"]
        require(evidence["verdict"] == "pulse",evidence)
        other = "clear" if name == "driven" else "above_peak"
        require(trial[other]["physical"]["verdict"] == "absent",trial)
        # Reordering and adding a threshold outside the signal range
        # must preserve every accepted point, increment and old observation.
        lines = deck.splitlines()
        requests = [line for line in lines if line.startswith(".measure")]
        more = [line for line in lines if line not in requests]
        probe = "z" if name == "driven" else "y"
        reordered = "\n".join(more+requests[::-1])

        def extended(level):
            return reordered+f"\n.measure extra v({probe}) fall=1 level={level} from=.1n"

        for text in (reordered,extended(2 if name == "driven" else .1)):
            changed = capture(text)
            require(changed[2:-1] == data[2:-1],name+" changed trajectory")
            added = read(changed)
            require(all(added[k] == trial[k] for k in trial),name+" changed measurement")
        check_csv(name,deck,data)
        if name == "driven":
            # Independent solution in scaled nanoseconds. After t=1 ns
            # and before 1.2 ns, y=11−10s−(10+1/e)exp(−s), s=t−1.
            s = math.log1p(.1/math.e)
            check_window(evidence["peak_bounds"],1-10*s)
            check_window(evidence["peak_time_window"],(1+s)*1e-9)
            check_window(evidence["rise_between"],math.log(2)*1e-9)
            end = 9-(10+1/math.e)*math.exp(-.2)
            check_window(evidence["fall_between"],(1.2+math.log((end+1)/1.5))*1e-9)

            # A requested 0.1 V fall now tightens the SDIRK secant error
            # test on a later interval. Keep the earlier answers identical.
            text = extended(.1)
            refined = capture(text)
            check_csv(name,text,refined)
            observations = read(refined)
            require(all(observations[k] == trial[k] for k in trial),"earlier pulse changed")
            extra = observations["extra"]["physical"]
            require(extra["verdict"] == "pulse",extra)
            fall = (1.2+math.log((end+1)/1.1))*1e-9
            check_window(extra["rise_between"],-math.log(.9)*1e-9)
            check_window(extra["fall_between"],fall)

            def interval(rows):
                for i in range(3,len(rows)-1):
                    if rows[i]["t"] >= fall:
                        return i,rows[i]["t"]-rows[i-1]["t"]
                raise AssertionError("missing falling interval")

            i,width = interval(data)
            require(refined[2:i] == data[2:i],"trajectory changed before falling interval")
            require(interval(refined)[1] < width,"falling interval did not refine")
            continue
        require(data[-1]["steps"] == 1,name+" did not exercise a single step")
        require(trial[case]["chord"]["rise"]["count"] == 0,trial)
        if name == "hidden":
            require(trial[case]["extension"]["rise"]["count"] == 1,trial)
            check_window(evidence["peak_bounds"],1+1e-6)
            check_window(evidence["rise_between"],.25e-6)
            check_window(evidence["fall_between"],.75e-6)
        else:
            require(trial[case]["extension"]["rise"]["count"] == 0,trial)
            require(read(data,0)[case]["physical"]["verdict"] == "unresolved",trial)
            gamma = 1-math.sqrt(.5)
            s = (2-math.sqrt(2))*gamma
            check_window(evidence["peak_time_window"],s*1e-6)
            check_window(evidence["peak_bounds"],1+4e-6*(gamma**2*s-gamma*s*s+s**3/6))
            # An unsupported device must never inherit a linear certificate.
            nonlinear = capture(deck+"D1 y 0 dm\n.model dm d(is=1e-30)\n")
            require(read(nonlinear)[case]["physical"]["verdict"] == "unresolved",
                    "nonlinear proof accepted")
        try:
            read(data[:-1])
        except ValueError:
            pass
        else:
            raise AssertionError("truncated run accepted")


if __name__ == "__main__":
    main()
