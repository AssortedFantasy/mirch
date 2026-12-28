"""Optional replay of fixed public migration fixtures against ngspice."""
import math
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from check import DAMPED, SHORT_PULSE, plan, run


def simulate(mirch, ngspice, source):
    project = plan(source)
    results = run(mirch, project)
    # Only the fixed, reviewed fixtures may reach the external simulator.
    reference = subprocess.run([ngspice, "-n", "-b"], input=source, capture_output=True,
                               text=True, check=True, timeout=30)
    readings = {key: float(value) for key, value in re.findall(
        r"^(duration|low|high|first|second|readout|mid|trip|start|later)\s*=\s*(\S+)", reference.stdout, re.M)}
    return results, readings


def check(mirch, ngspice, name):
    source = (HERE / f"{name}.cir").read_text(encoding="ascii")
    results, readings = simulate(mirch, ngspice, source)
    expected = 2.4e-9 if name.startswith("second") else 2000 * 150e-12 * math.log(7/3)
    for tool, values, tolerance in [(mirch, results, 1e-15), (ngspice, readings, 1e-12)]:
        # ngspice -b prints six significant digits for the two separate times.
        dt = values["duration"] if name.endswith("-pair") else values["high"] - values["low"]
        if not math.isclose(dt, expected, rel_tol=0, abs_tol=tolerance):
            raise AssertionError(f"{name} in {tool} gave {dt} s, expected {expected} s")


def parameters(mirch, ngspice):
    for name, before, after, expected in [
        ("trim", "", "", {"first": 1/5.2, "second": 1/3.2}),
        ("trim", "ratio=3", "ratio=4", {"first": 1/7.2, "second": 1/3.2}),
        ("trim", "{sheet / 2}", "sheet/2", {"first": 1/5.2, "second": 1/3.2}),
        ("offset", "", "", {"readout": .75}),
        ("offset", "top=2k", "top=3k", {"readout": 1}),
        ("offset", "bias=0", "bias=10", {"readout": .78}),
    ]:
        source = (HERE / f"{name}.cir").read_text(encoding="ascii").replace(before, after)
        results, readings = simulate(mirch, ngspice, source)
        for key, voltage in expected.items():
            assert math.isclose(results[key], voltage, abs_tol=1e-12, rel_tol=0), (name, after, results)
            assert math.isclose(readings[key], voltage, abs_tol=5e-7, rel_tol=0), (name, after, readings)


if __name__ == "__main__":
    parameters(sys.argv[1], sys.argv[2])
    for source in (DAMPED, SHORT_PULSE):
        results, readings = simulate(sys.argv[1], sys.argv[2], source)
        assert results.keys() == readings.keys()
        for key, value in results.items():
            assert math.isclose(value, readings[key], rel_tol=3e-6), (key, value, readings[key])
    for case in ("pullup", "pullup-pair", "pullup-param", "pullup-subckt", "second", "second-pair"):
        check(sys.argv[1], sys.argv[2], case)
