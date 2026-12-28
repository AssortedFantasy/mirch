"""Fingerprint the bound sources, including snapshots changed on disk."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()

def digest(data):
    return hashlib.sha256(data).hexdigest()

def run(*args, data=None, code=0):
    proc = subprocess.run([exe, *args], input=data, capture_output=True, timeout=15)
    assert proc.returncode == code, (args, proc.stderr, proc.stdout[:500])
    return json.loads(proc.stdout)

def check_files(record, files):
    assert record["schema"] == "mirch.record.v1"
    assert record["build"]["sha256"] == build
    assert record["inputs"] == [{"path": str(p), "bytes": len(data), "sha256": digest(data)}
                                 for p, data in files]

build = digest(exe.read_bytes())
deck = b"Vs in 0 1\nRa in out 1k\nRb out 0 1k\n.op\n.measure result v(out)\n"
row = run("run", "-", "--record", data=deck)
check_files(row["record"], [("-",deck)])
assert row["results"]["result"]["value"] == .5
bad = run("check", "-", "--record", data=b"bad\n", code=1)
assert bad["status"] == "invalid" and "record" not in bad
failed = run("-", "--record", data=b"V1 a 0 1\nV2 a 0 2\n.op\n.measure a v(a)\n", code=1)
assert failed["solve"] == "failed" and failed["record"]["inputs"]

filt = Path("examples/filter.mi")
args = (filt, "--experiment", "charge", "dut.c=3nF", "--ask", "extra = at(step.v(out), 2us)")
case = run(*args, "--record", code=1)
plain = run(*args, code=1)
assert case["results"] == plain["results"] and case["status"] == "incomplete"
assert "record" not in plain and case["stats"]["method"] == plain["stats"]["method"]
r = case["record"]
assert r["request"]["asks"] == [args[-1]] and r["request"]["overrides"] == [args[3]]
assert r["experiment"]["queries"][-1]["at"] == 2e-6
assert r["experiment"]["derived"][0]["inputs"] == ["low","high"]
assert run("check", *args, "--record")["record"] == r
# The lightweight mode fingerprints the same bytes without binding its
# output to a specific solver build or requiring the full source record.
lite = dict(schema="mirch.inputs.v1", inputs=r["inputs"])
assert run("--inspect", *args, "--record-inputs")["record"] == lite
# Keep every bound observation, including derived inputs, while omitting
# the netlist from each comparison request.
short = run("--inspect", *args, "--experiment-only", "--record-inputs")
assert short == dict(r["experiment"], record=lite, dc_voltages={"drive": 1})
for flags in ((filt,), ("inspect", filt, "dut"), ("--stream",)):
    proc = subprocess.run([exe, *flags, "--experiment-only"], capture_output=True, timeout=10)
    assert proc.returncode == 2 and b"E_OPTION" in proc.stderr, flags
assert run("check", *args, "--record-inputs")["record"] == lite
case = run(*args, "--record-inputs", code=1)
assert case["record"] == lite and case["results"] == plain["results"]
for flags in (("--record",), ("--inspect", filt, "dut"), ("sensitivity", filt)):
    proc = subprocess.run([exe, *flags, "--record-inputs"], capture_output=True, timeout=10)
    assert proc.returncode == 2 and b"E_OPTION" in proc.stderr, flags


# Inspect a sequence of designs before choosing what to solve. A
# contradictory circuit can still be inspected. A malformed case must
# not corrupt the next reply or make it look like a completed analysis.
with tempfile.TemporaryDirectory(prefix="mirch inspect ") as tmp:
    singular = Path(tmp)/"short.cir"
    singular.write_bytes(b"V1 a 0 1\nV2 a 0 2\n.op\n.measure a v(a)\n")
    waveform = Path(tmp)/"wave.cir"
    waveform.write_text("Vp a 0 pwl(0 1 1n 1)\nVn b 0 -2\nI1 a b 3m\n.tran to=1n\n.measure q i(Vp) integral\n")
    short = run("--stream", "--inspect", "--experiment-only",
                data=f'supply "{waveform}" Vn.dc=-3.5\n'.encode())
    assert short["dc_voltages"] == {"Vn": -3.5} and "devices" not in short, short
    lines = (f'a {filt} --experiment charge dut.c=3nF --ask "{args[-1]}"\n'
             'b - --experiment bandwidth\n'
             'invalid - --experiment\n'
             f'c "{singular}"\n'
             f'd {filt} --experiment charge\n')
    proc = subprocess.run([exe, "--stream", "--inspect", "--reuse", "--record-inputs"],
                          input=lines, text=True, capture_output=True, timeout=10)
    assert proc.returncode == 1, proc.stderr
    a, b, invalid, c, d = map(json.loads, proc.stdout.splitlines())
    assert invalid["case"] == "invalid" and invalid["status"] == "invalid"
    assert invalid["solve"] == "not_run" and invalid["error"]["code"] == "E_OPTION"
    for name, row, binding in (("a", a, args), ("b", b, (filt, "--experiment", "bandwidth")),
                               ("c", c, (singular,)), ("d", d, (filt, "--experiment", "charge"))):
        expected = run("--inspect", "--record-inputs", *binding)
        assert row == dict(expected, case=name, status="ok", solve="not_run"), row


with tempfile.TemporaryDirectory(prefix="mirch record λ ") as tmp:
    root = Path(tmp)
    cards = root/"cards"
    cards.mkdir()
    typed = root/"part.mi"
    typed.write_bytes(Path("tests/mi_device/bias.mi").read_bytes())
    outer = cards/"bias.cir"
    inner = cards/"active.cir"
    outer.write_text('.include "active.cir"\n')
    first = Path("tests/mi_device/cards/bias.cir").read_bytes()
    inner.write_bytes(first)
    native = root/"part.cir"
    native.write_text('V1 in 0 1\n.include "resistors"\n.op\n.measure v v(out)\n')
    resistors = root/"resistors"
    resistors.write_text("Ra in out 1k\nRb out 0 1k\n")

    p = subprocess.Popen([exe, "--stream", "--reuse", "--record"], stdin=subprocess.PIPE,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    def ask(path, edit=""):
        print('q', json.dumps(str(path), ensure_ascii=False), edit, file=p.stdin, flush=True)
        return json.loads(p.stdout.readline())

    before = ask(typed)
    old = [(typed, typed.read_bytes()), (outer, outer.read_bytes()), (inner, first)]
    check_files(before["record"], old)
    ts = inner.stat()
    second = first.replace(b"0.4",b"0.6")
    assert len(first) == len(second)
    inner.write_bytes(second)
    os.utime(inner, ns=(ts.st_atime_ns, ts.st_mtime_ns))
    frozen = ask("-")
    check_files(frozen["record"], old)
    assert frozen["results"] == before["results"]
    assert frozen["record"]["request"]["path"] == "-"
    live = ask(typed)
    check_files(live["record"], old[:2]+[(inner,second)])
    assert live["results"] != before["results"]
    check_files(ask(native)["record"], [(native,native.read_bytes()), (resistors,resistors.read_bytes())])
    resistors.unlink()
    assert ask("-", "Ra.r=3k")["results"]["v"]["value"] == .25
    assert ask(native)["status"] == "invalid"
    assert ask("-")["error"]["code"] == "E_SNAPSHOT"
    p.stdin.close()
    assert p.wait(timeout=5) == 1

    trace = root/"run.csv"
    v = run("examples/cell/chain.cir", "--record", "--trace", trace)
    assert v["record"]["request"]["trace"] == str(trace)
    assert trace.stat().st_size > 0

# Standalone and stream requests should identify exactly the same experiment.
for path, command, options in (
        ("bench/noise/divider.cir", "bias", ("R1",)),
        ("bench/noise/divider.cir", "noise", ("--input", "V1", "--band", "1", "10", "3")),
        ("tests/ports/line.cir", "ports", ("--port", "tx,0,50", "--port", "rx,0,50"))):
    one = run("--record", command, path, *options)
    fields = " ".join(("trial", path, "--" + command, *options))
    stream = run("--stream", "--record", data=(fields + "\n").encode())
    assert stream["record"] == one["record"]
    assert one["record"]["request"]["analysis"] == ["--" + command, *options]
    lite = run(command, path, "--record-inputs", *options)
    assert lite["record"] == dict(schema="mirch.inputs.v1", inputs=one["record"]["inputs"])

unsupported = run("--record", "ports", "--network", "missing.s1p", "a,0", "--port", "a,0,50", code=2)
assert unsupported["error"]["code"] == "E_OPTION" and "record" not in unsupported
