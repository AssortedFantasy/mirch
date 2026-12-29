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


# A named result preserves full-inspect fields. The default stays text
# until --json is requested, regardless of the position of the option.
def read(*args, **kwargs):
    return json.loads(run(*args, **kwargs).stdout)


whole = read(*args, "dut.c=3nF")
for command in [(*args, "dut.store", "--json"), ("inspect", "--json", *args[1:], "dut.store"),
                ("--inspect", *args[1:], "--json", "dut.store")]:
    chosen = read(*command, "dut.c=3nF")
    assert chosen["solve"] == "not_run" and chosen["status"] == "ok"
    assert chosen["item"] == "dut.store" and chosen["devices"] == [whole["devices"][1]]
    assert chosen["bindings"] == {k: whole["bindings"][k] for k in ["dut.c", "dut.store.value"]}
    assert chosen["occurrences"] == {"dut.store": whole["occurrences"]["dut.store"]}
assert set(read(*args, "dut", "--json")["bindings"]) == {"dut.r", "dut.c"}
assert read(*args, "dut.c", "--json", "dut.c=3nF")["bindings"]["dut.c"]["overridden"]
node = read(*args, "dut.output", "--json", "--record-inputs")
assert node["node"] == "out" and node["record"]["schema"] == "mirch.inputs.v1"
assert [d["name"] for d in node["devices"]] == ["dut.feed", "dut.store"]
rise = read(*args, "rise", "--json")
assert rise["derived"] == [derived[0]] and rise["queries"] == whole["queries"][:2]
assert read(*args, "final", "--json")["queries"] == [whole["queries"][2]]
for names in [("--json", "DUT.store"), ("DUT.store", "--json")]:
    error = read(*args, *names, success=False)
    assert error["status"] == "invalid" and error["error"]["code"] == "E_NAME"

# Vdd is both a device and a net. Ground should only include devices
# with an actual ground terminal, never unused entries in the pin array.
native = """Vdd vdd 0 1
R1 vdd mid 1k
R2 mid 0 1k
.op
.measure tap v(mid)
"""
device = read("inspect", "-", "vDD", "--json", "Vdd.dc=2", text=native)
assert len(device["devices"]) == 1 and device["devices"][0]["value"] == 2
assert read("inspect", "-", "--json", "TAP", text=native)["queries"][0]["probe"] == "v(mid)"
ground = read("inspect", "-", "0", "--json", text=native)
assert ground["node"] == "0" and [d["name"] for d in ground["devices"]] == ["Vdd", "R2"]
assert not run("check", "-", text=native).stdout
assert read("check", "-", "--json", text=native) == dict(case="default", solve="not_run", status="ok")
bad = read("check", "--json", "-", "missing=2", success=False, text=native)
assert bad["status"] == "invalid" and bad["error"]["code"] == "E_OVERRIDE"

rows = f'''a "{deck}" --experiment charge dut.output dut.c=3nF
b - --experiment charge bad_name
c - --experiment charge dut.store
d - --experiment charge
'''
stream = run("--stream", "--inspect", "--reuse", text=rows, success=False)
a, b, c, d = map(json.loads, stream.stdout.splitlines())
assert a["node"] == "out" and a["devices"] == whole["devices"][:2]
assert b["case"] == "b" and b["error"]["code"] == "E_NAME"
assert c["devices"] == [d["devices"][1]] and c["devices"][0]["value"] == 1e-9
assert "item" not in d and "node" not in d

many = "V1 n 0 1\n.tran to=1u\n" + "".join(
    f".measure miss{i} v(n) rise=1 level=2\n" for i in range(25))
msg = run("run", "-", "--ask", "actual v(n) at=1u", success=False, text=many).stdout
assert "5 unresolved" in msg and "actual" in msg, msg
msg = run("run", "-", "--ask", "tran actual v(n) at=1u", success=False, text=many).stdout
assert "5 unresolved" in msg and "actual" in msg, msg
msg = run("run", "-", "--ask", " v (n) at=1u ", "--ask", "v(n) at=0", success=False, text=many).stdout
assert "5 unresolved" in msg and "v (n) at=1u" in msg and "v(n) at=0" in msg, msg
checked = "net n\ndrive = V(n,0,1V)\ntone = op()\n" + "".join(
    f"read{i} = tone.v(n)\n" for i in range(25))
msg = run("run", "--mi", "-", "--ask", "actual=tone.v(n)", text=checked).stdout
assert "5 additional" in msg and "actual" in msg, msg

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
