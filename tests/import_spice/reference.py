"""Optional replay of the six public migration fixtures against ngspice."""
import math
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from check import plan, run


def check(mirch, ngspice, name):
    source = (HERE / f"{name}.cir").read_text(encoding="ascii")
    project = plan(source)
    results = run(mirch, project)
    # Only the fixed, reviewed fixtures may reach the external simulator.
    reference = subprocess.run([ngspice, "-n", "-b"], input=source, capture_output=True,
                               text=True, check=True, timeout=30)
    readings = {key: float(value) for key, value in re.findall(
        r"^(duration|low|high)\s*=\s*(\S+)", reference.stdout, re.M)}
    expected = 2.4e-9 if name.startswith("second") else 2000 * 150e-12 * math.log(7/3)
    for tool, values, tolerance in [(mirch, results, 1e-15), (ngspice, readings, 1e-12)]:
        # ngspice -b prints six significant digits for the two separate times.
        dt = values["duration"] if name.endswith("-pair") else values["high"] - values["low"]
        if not math.isclose(dt, expected, rel_tol=0, abs_tol=tolerance):
            raise AssertionError(f"{name} in {tool} gave {dt} s, expected {expected} s")


if __name__ == "__main__":
    for case in ("pullup", "pullup-pair", "pullup-param", "pullup-subckt", "second", "second-pair"):
        check(sys.argv[1], sys.argv[2], case)
