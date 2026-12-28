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
for cell in rows:
    if cell["model"] not in ("BSIM4", "CMG"):
        assert cell["status"] == "pass", cell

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
    assert len(checked) == len(rows)
    for cell in checked:
        assert cell["status"] == "pass", cell
    for model in ("BSIM4", "CMG"):
        for analysis in ("dc", "ac", "tran", "noise", "adjoint"):
            key = (model, analysis, "voltage")
            assert cases[key]["status"] == "unverified", cases[key]
            cell, = [c for c in checked if (c["model"], c["analysis"], c["probe"]) == key]
            assert cell["status"] == "pass" and cell["reference"] == "ngspice-47", cell
        for analysis in ("dc", "tran"):
            key = (model, analysis, "power")
            assert cases[key]["status"] == "unverified", cases[key]
            cell, = [c for c in checked if (c["model"], c["analysis"], c["probe"]) == key]
            assert cell["status"] == "pass" and cell["reference"] == "ngspice-47", cell
            if analysis == "tran":
                # The gate has a constant voltage but nonzero displacement.
                # Even with the *reference* voltage, drain work alone fails.
                vd, = [c["expected"] for c in checked if c["model"] == model and
                       c["analysis"] == "tran" and c["probe"] == "voltage"]
                drain = dict(unit="W", status="ok", value=1.5e-6*vd)
                fake = dict(solve="ok", status="ok", results={"m": drain})
                assert scoreboard.grade(cell.copy(), 0, fake)[0] == "error", cell

# One offline decision has deliberately passing and failing designs.
# A missing optional kit must not terminate later independent questions.
out = StringIO()
with redirect_stdout(out):
    code = scoreboard.main(["--mirch", options.mirch, "--json", "--boss", "sram", "intermod"])
skipped, rf = json.loads(out.getvalue())["cases"]
assert code == 1 and skipped["status"] == "skipped" and "--process" in skipped["detail"]
assert rf["status"] == "pass", rf
summary = rf["report"]
assert summary["solved"] == summary["requested"] == 4
assert summary["rows"]["0.02"]["hb5"]["meets_limit"]
assert not summary["rows"]["0.04"]["hb5"]["meets_limit"]
assert rf["wall_s"] >= summary["seconds"] > 0
# Timing must never hide an incorrect calculation or a missing setup.
for status in ("skipped", "error", "unverified", "pass"):
    row = dict(status=status, wall_s=5, detail="original")
    scoreboard.boss.check_wall(row, 4.)
    assert row["max_wall_s"] == 4
    if status == "pass":
        assert row["status"] == "slow" and "exceeds" in row["detail"]
    else:
        assert (row["status"], row["detail"]) == (status, "original")
assert scoreboard.boss.budgets(["link=1.5"], ["link"]) == {"link": 1.5}
for specs in (["link=nan"], ["link=inf"], ["link=0"], ["link"], ["link=1", "link=2"], ["ota=1"]):
    try:
        scoreboard.boss.budgets(specs, ["link"])
    except ValueError:
        continue
    raise AssertionError(specs)
grade = scoreboard.boss.grade
assert "sram384" not in scoreboard.boss.DEFAULTS
assert set(scoreboard.boss.DEFAULTS) <= set(scoreboard.boss.RUNNERS)
assert grade(dict(summary, solved=3), 0)[0] == "error"
assert grade(dict(summary, errors=["E_STEP"]), 0)[0] == "error"
assert grade(dict(summary, verified=False), 0)[0] == "unverified"
assert grade(summary, 1)[0] == "error"
for fields in (dict(requested=0, solved=0), dict(solved=True), dict(seconds=float("nan")),
               dict(errors=""), dict(verified=1)):
    try:
        grade(dict(summary, **fields), 0)
    except ValueError:
        continue
    raise AssertionError(fields)
