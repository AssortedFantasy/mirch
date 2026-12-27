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

    for name in ["hidden","alias","driven"]:
        deck = (HERE/f"{name}.cir").read_text()
        data = capture(deck)
        case = "pulse" if name == "driven" else "hit"
        trial = read(data)
        evidence = trial[case]["physical"]
        require(evidence["verdict"] == "pulse",evidence)
        other = "clear" if name == "driven" else "above_peak"
        require(trial[other]["physical"]["verdict"] == "absent",trial)
        # Rearrange requests and add an unrelated probe without changing
        # accepted points, either increment or any existing observation.
        lines = deck.splitlines()
        requests = [line for line in lines if line.startswith(".measure")]
        more = [line for line in lines if line not in requests]
        probe = "z" if name == "driven" else "y"
        changed = capture("\n".join(more+requests[::-1]+[
            f".measure extra v({probe}) fall=1 level=.1 from=.1n"]))
        require(changed[2:-1] == data[2:-1],name+" changed trajectory")
        require(read(changed)[case] == trial[case],name+" changed measurement")
        with tempfile.TemporaryDirectory() as folder:
            trace = Path(folder)/"points.csv"
            result = subprocess.run([args.mirch,"--generic","--trace",trace,"-"],
                                    input=deck,text=True,capture_output=True,timeout=10)
            require(result.returncode == 1 and json.loads(result.stdout)["solve"] == "ok",
                    (name,result.stdout,result.stderr))
            with trace.open() as f:
                rows = [list(map(float,row)) for row in list(csv.reader(f))[1:]]
            require(rows == [[x["t"],*x["x"]] for x in data[2:-1]],name+" trace disagreed")
        if name == "driven":
            # Independent solution in scaled nanoseconds. After t=1 ns
            # and before 1.2 ns, y=11−10s−(10+1/e)exp(−s), s=t−1.
            s = math.log1p(.1/math.e)
            check_window(evidence["peak_bounds"],1-10*s)
            check_window(evidence["peak_time_window"],(1+s)*1e-9)
            check_window(evidence["rise_between"],math.log(2)*1e-9)
            end = 9-(10+1/math.e)*math.exp(-.2)
            check_window(evidence["fall_between"],(1.2+math.log((end+1)/1.5))*1e-9)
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
