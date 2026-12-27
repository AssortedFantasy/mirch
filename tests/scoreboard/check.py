"""Replay the matrix and verify that a numerical answer is needed for a pass."""
import argparse
from contextlib import redirect_stdout
from io import StringIO
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import scoreboard

parser = argparse.ArgumentParser()
parser.add_argument("mirch")
parser.add_argument("--osdi")
parser.add_argument("--ngspice")
options = parser.parse_args()
args = ["--mirch", options.mirch, "--json"]
if options.osdi:
    args.extend(["--osdi", options.osdi])
out = StringIO()
with redirect_stdout(out):
    code = scoreboard.main(args)
rows = json.loads(out.getvalue())["cases"]
cases = {(c["model"], c["analysis"], c["probe"]): c for c in rows}
assert len(cases) == len(rows) == 7 * (5*3 + 2)
assert code == int(any(c["status"] != "pass" for c in rows))
for key in [("R", "dc", "current"), ("R", "noise", "voltage"), ("VCCS", "tran", "current"),
            ("MOS1", "ac", "voltage"), ("C", "adjoint", "sense"), ("C", "tran", "voltage")]:
    assert cases[key]["status"] == "pass", cases[key]

# At one time constant, the 5 mV/tau ramp has moved the node by 5 mV/e.
rc = cases["C", "tran", "voltage"]
assert math.isclose(rc["expected"], .01 + .005/math.e, rel_tol=1e-7)
assert math.isclose(rc["actual"], .01 + .005/math.e, rel_tol=2e-4)
# A refusal, a failed solve, a wrong sign or unit, and a result without
# an independent target must remain distinguishable in the report.
for error, status in [("E_PROBE", "missing"), ("E_NEWTON", "error")]:
    row = {"error": {"code": error, "message": "synthetic diagnostic"}}
    assert scoreboard.grade(rc, 1, row)[0] == status
m = dict(unit="V", value=rc["expected"], status="ok")
row = dict(solve="ok", status="ok", results={"m": m})
assert scoreboard.grade(dict(rc, expected=None), 0, row)[0] == "unverified"
assert scoreboard.grade(rc, 1, row)[0] == "error"
m["value"] *= -1
assert scoreboard.grade(rc, 0, row)[0] == "error"
m.update(unit="A", value=rc["expected"])
assert scoreboard.grade(rc, 0, row)[0] == "error"


# The adjoint's zero derivative follows from the ideal current drive.
# Without an independent DC value this alone cannot earn a pass.
adj = dict(model="BSIM4", analysis="adjoint", probe="voltage", expected=0, dc_expected=None)
m.update(unit="V", value=.1, derivatives={"Rs.r": 0})
assert scoreboard.grade(adj, 0, row)[0] == "unverified"
assert scoreboard.grade(dict(adj, dc_expected=.11), 0, row)[0] == "error"
assert scoreboard.grade(dict(adj, dc_expected=.1), 0, row)[0] == "pass"

# Optional integration with ngspice 47 and the combined model build.
if options.ngspice:
    out = StringIO()
    with redirect_stdout(out):
        scoreboard.main([*args, "--ngspice", options.ngspice])
    checked = json.loads(out.getvalue())["cases"]
    for model in ("BSIM4", "CMG"):
        for analysis in ("dc", "ac", "tran", "adjoint"):
            key = (model, analysis, "voltage")
            assert cases[key]["status"] == "unverified", cases[key]
            cell, = [c for c in checked if (c["model"], c["analysis"], c["probe"]) == key]
            assert cell["status"] == "pass" and cell["reference"] == "ngspice-47", cell
