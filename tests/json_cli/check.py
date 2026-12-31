"""CLI validation, analysis failures and stream framing under strict UTF-8."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
divider = b"V1 a 0 2\nR1 a b 1k\nR2 b 0 1k\n.op\n.measure tap v(b)\n"


def unique(items):
    result = dict(items)
    assert len(result) == len(items), items
    return result


def run(*args, code=0, data=divider, env=None):
    p = subprocess.run([exe, *args], input=data, capture_output=True, timeout=10, env=env)
    assert p.returncode == code, (args, p)
    p.stderr.decode("utf-8")
    return [json.loads(line, object_pairs_hook=unique) for line in p.stdout.decode("utf-8").split("\n") if line]


def invalid(*args, code=2, **kwargs):
    row, = run(*args, code=code, **kwargs)
    assert (row["case"], row["solve"], row["status"]) == ("default", "not_run", "invalid"), row
    assert row["error"]["message"] and "results" not in row, row
    return row["error"]["code"]


for command, code in (("run", 2), ("check", 2), ("inspect", 2), ("sensitivity", 2),
                      ("outline", 2), ("bias", 2), ("ports", 2), ("pss", 2), ("stb", 3),
                      ("tolerance", 3), ("skew", 3), ("noise", 3), ("disturb", 1), ("fault", 1)):
    for flags in [("--threads", "0", "--json"), ("--json", "--threads", "0")]:
        assert invalid(command, *flags, "-", code=code) == "E_OPTION"

for args in [("run", "-", "--typo"), ("bias", "-", "--explain"), ("check", "-", "--profile"),
             ("run", "-", "--trace"), ("run", "-", "--trace-window", "0"),
             ("run", "-", "--seed", "-1"), ("sensitivity", "-", "--wrt"),
             ("inspect", "-", ""), ("ports", "--touchstone"), ("--version", "--typo"), ("run",)]:
    assert invalid(*args, "--json") == "E_OPTION"
assert invalid("--stream", "--reuse", "--json", env=dict(os.environ, MIRCH_THREADS="0")) == "E_OPTION"
assert invalid("run", "-", "--osdi", "missing.osdi", "--json").startswith("E_")
assert not run("run", "--typo", "--", "--json", code=2)
assert not run("bias", "-", "--explain", code=2)

for args in [("inspect", "-"), ("inspect", "-", "V1"),
             ("inspect", "examples/filter.mi", "--experiment", "charge"),
             ("inspect", "examples/filter.mi", "--experiment", "charge", "--experiment-only")]:
    info, = run(*args, "--json")
    assert (info["case"], info["solve"], info["status"]) == ("default", "not_run", "ok")

# An ideal source fixes v(a) at 2 V. A second source demanding 1 V is inconsistent.
conflict = b"V2 a 0 1\n" + divider
for command in ("run", "bias"):
    row, = run(command, "-", "--json", code=1, data=conflict)
    assert row["status"] == row["solve"] == "failed" and row["error"]["code"] == "E_CONFLICT", row
bias, = run("bias", "-", "--json")
assert bias["status"] == bias["solve"] == "ok" and bias["nodes"]["b"] == 1

# Truncated, overlong, surrogate, out-of-range and stray continuation bytes.
bad = [b"\xff\xfe", b"\xf0\x9f", b"\xc0\xaf", b"\xe0\x80\x80",
       b"\xed\xa0\x80", b"\xf4\x90\x80\x80", b"\x80"]
good = 'Ω_λ_€_🔌_"\\'
with tempfile.TemporaryDirectory() as tmp:
    deck = Path(tmp, "divider.cir")
    deck.write_bytes(divider)
    requests = f'first "{deck}"\n'.encode()
    requests += b"".join(key + b" -\n" for key in bad) + good.encode() + b" - R1.r=3k\n"
    first, *errors, last = run("--stream", "--reuse", code=1, data=requests)
    assert first["results"]["tap"]["value"] == 1
    bias, = run("--stream", data=f'bias "{deck}" --bias\n'.encode())
    assert bias["case"] == "bias" and bias["status"] == bias["solve"] == "ok"
    for key, error in zip(bad, errors, strict=True):
        assert error["case"] is None and error["case_hex"] == key.hex()
        assert error["error"]["code"] == "E_CASE" and error["solve"] == "not_run"
    assert last["case"] == good and last["results"]["tap"]["value"] == .5

# Also exercise the encoder itself on a malformed command-line byte.
row, = run("run", "-", b"--bogus-\xff", "--json", code=2)
assert "--bogus-\ufffd" in row["error"]["message"]
