"""Replay the matrix and verify that a numerical answer is needed for a pass."""
from contextlib import redirect_stdout
from io import StringIO
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools import scoreboard

out = StringIO()
with redirect_stdout(out):
    code = scoreboard.main(["--mirch", sys.argv[1], "--json"])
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
