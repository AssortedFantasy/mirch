"""Optional folded RC receiver check with both compact model backends."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

wave = (Path(__file__).resolve().parents[2]/"models/mixed/buffer.cir").read_text()
extra = "".join(f"R{i} out q{i} 1k\nC{i} q{i} 0 .5f\n" for i in range(4))
extra += "Cc1 q0 q1 2f\nCc2 q1 q2 1f\nCc3 q2 q3 3f\n"
deck = wave.replace(".tran", extra + ".tran").replace(".end", ".measure late v(q3) at=240p\n.end")
cmd = [sys.argv[1], "--osdi", sys.argv[2]]


def run(mode, path):
    data = f'a "{path}"\nb - R0.r=2k\nc -\n'
    p = subprocess.run([*cmd, mode, "--stream", "--reuse"], text=True, input=data,
                       capture_output=True, timeout=60)
    assert not p.returncode, (mode,p.stderr)
    rows = list(map(json.loads,p.stdout.splitlines()))
    assert [r["case"] for r in rows] == ["a","b","c"]
    assert all(r["status"] == "ok" for r in rows)
    assert rows[0]["results"] == rows[2]["results"]
    return rows


with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"loads.cir"
    path.write_text(deck)
    full = run("--generic",path)
    folded = run("--fold",path)
    # Original driver has ten private BSIM4 and CMG nodes. The resistor
    # change breaks the equal-voltage class through the coupling chain.
    assert [r["stats"]["unknowns"] for r in full] == [22,22,22]
    assert [r["stats"]["unknowns"] for r in folded] == [19,22,19]
    for a,b in zip(full,folded):
        assert a["results"].keys() == b["results"].keys()
        for key,ref in a["results"].items():
            tol = {"s":1e-13, "C":5e-18, "V":5e-5}[ref["unit"]]
            value = b["results"][key]["value"]
            assert math.isclose(value,ref["value"],abs_tol=tol), (key,value,ref)
