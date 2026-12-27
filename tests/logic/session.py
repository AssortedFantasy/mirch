"""Verify measured answers are independent of script history and probe order."""
import json
from pathlib import Path
import subprocess
import sys

binary = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"
deck = Path(__file__).with_name("race.cir").resolve()
cases = [
    ("base", []),
    ("ask", ["--ask", "q i(Vdd) integral"]),
    ("edit", ["Cx6.c=11f"]),
    ("probe", ["Cx6.c=11f", "--ask", "peak v(x3) at=1170p"]),
    ("current", ["Cx6.c=11f", "--ask", "q i(Vdd) integral from=1030p to=1157.85p"]),
    ("tight", ["Cx6.c=11f", "tran.rtol=.00001", "tran.atol=.0000001"]),
    ("restore", []),
]


def run(cases, reuse):
    options = ["--reuse"] if reuse else []
    requests = []
    for i, (name, args) in enumerate(cases):
        path = "-" if reuse and i else str(deck)
        fields = [name, json.dumps(path)] + [json.dumps(arg) for arg in args]
        requests.append(" ".join(fields))
    proc = subprocess.run([binary, "--logic", "--stream", *options],
                          input="\n".join(requests)+"\n", capture_output=True, text=True)
    assert proc.returncode == 0, (proc.stderr, proc.stdout)
    rows = {r["case"]: r for r in map(json.loads, proc.stdout.splitlines())}
    assert len(rows) == len(cases)
    return rows


cold = run(cases, False)
warm = run(cases, True)
reverse = run(cases[::-1], True)
for name, _ in cases:
    for script in (warm, reverse):
        assert script[name]["results"] == cold[name]["results"], (name, script[name])
        assert script[name]["stats"]["method"] == "logic-radau"
for name in ("ask", "probe", "current"):
    assert warm[name]["stats"]["steps"] == 0, warm[name]
    assert warm[name]["stats"]["logic_reused"] == 12
assert warm["edit"]["stats"]["logic_computed"] == 1
assert warm["tight"]["stats"]["logic_computed"] == 12
