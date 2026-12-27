"""Inspect circuit identity, dependency names, and omitted measurement statuses."""
from pathlib import Path
import json
import subprocess
import sys

root = Path(__file__).resolve().parents[2]
deck = root / "examples/filter.mi"


def run(*args, success=True, text=""):
    p = subprocess.run([sys.argv[1], *args], text=True, input=text, capture_output=True)
    assert (p.returncode == 0) == success, (args, p.stdout, p.stderr)
    return p


args = ["inspect", deck, "--experiment", "charge"]
derived = json.loads(run(*args).stdout)["derived"]
assert derived[0]["inputs"] == ["low", "high"]
assert derived[1]["inputs"] == ["charge_in"] and derived[1]["source"] == "drive"
for node in ["out", "dut.output"]:
    msg = run(*args, node, "dut.c=3nF").stdout
    assert "Node out" in msg and "dut.store" in msg and "3 nF" in msg, msg
assert "E_NAME" in run(*args, "LOW", success=False).stderr
assert "E_NAME" in run(*args, "DUT.Store", success=False).stderr
msg = run("inspect", root/"examples/cell/chain.cir", "X6").stdout
assert "C6" in msg and "Mn6" in msg and "Mp6" in msg, msg
many = "V1 n 0 1\n.tran to=1u\n" + "".join(
    f".measure miss{i} v(n) rise=1 level=2\n" for i in range(25))
msg = run("run", "-", "--ask", "actual v(n) at=1u", success=False, text=many).stdout
assert "5 unresolved" in msg and "actual" in msg, msg

# A requested sample just after a source breakpoint has a distinct
# physical meaning, even at the next representable time.
corners = """V1 n 0 1
.tran to=2m
.measure on v(n) at=1m
.measure after v(n) at=1.000000001m
.measure adjacent v(n) at=0.0010000000000000002
.measure low v(n) min from=1.000000001m to=1.000000002m
"""
msg = run("run", "-", text=corners).stdout
assert "at 1 ms" in msg and "at 1.000000001 ms" in msg, msg
assert "at 1.0000000000000002 ms" in msg, msg
assert "1.000000001 ms to 1.000000002 ms" in msg, msg


requests = f"""base "{deck}"
freq - --experiment bandwidth dut.c=3nF --ask "extra = real(tone.v(out))"
bad - --experiment charge --experiment bandwidth
undo -
"""
stream = run("--stream", "--reuse", "--experiment", "charge", success=False, text=requests)
base, freq, bad, undo = map(json.loads,stream.stdout.splitlines())
assert base["results"] == undo["results"]
assert bad["error"]["code"] == "E_OPTION"
assert .316 < freq["results"]["amplitude"]["value"] < .317
assert abs(freq["results"]["extra"]["value"]-.1) < 1e-12
