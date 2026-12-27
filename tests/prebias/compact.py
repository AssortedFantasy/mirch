"""Charged latches and independent clamped DC and transient solves on a BSIM4 ring."""
import argparse
from itertools import pairwise
import json
import math
from pathlib import Path
import struct
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
LATCH, RING = HERE / "latch.mi", HERE / "ring.cir"


def close(actual, expected, tol):
    assert abs(actual - expected) <= tol, (actual, expected, tol)


def run(*args, batch=None):
    cmd = [options.mirch, "--osdi", options.osdi, *args]
    p = subprocess.run(cmd, input=batch, capture_output=True, text=True, timeout=30)
    assert p.returncode == 0, (cmd, p.stdout, p.stderr)
    records = []
    for line in p.stdout.splitlines():
        row = json.loads(line)
        assert row["status"] == "ok", row
        record = {k: v["value"] for k, v in row["results"].items()}
        bias = row["stats"]["prebias"]
        assert bias["current_ramp"] == 5e-12, bias
        record.update({"i_"+c["node"]: c["amps_to_ground"] for c in bias["clamps"]})
        records.append(record)
    return records if batch else records[0]


def latches():
    cases = []
    expected = []
    for family in ("bulk", "fin"):
        high = run(LATCH, "--experiment", family)
        low = run(LATCH, "--experiment", family, "initial=180mV")
        fine = run(LATCH, "--experiment", family, "tran.rtol=1e-5", "tran.maxstep=0.5ps")
        close(high["start"], 0.44, 1e-12)
        assert high["bit"] > 0.799 and low["bit"] < -0.799 and high["charge"] < 0
        for k in ("start", "release", "bit"):
            close(high[k], -low[k], 1e-7)
            close(high[k], fine[k], 2e-5)
        close(high["i_q"], low["i_qb"], 1e-13)
        close(high["i_qb"], low["i_q"], 1e-13)
        close(high["charge"], fine["charge"], abs(fine["charge"])*2e-4)
        if options.report:
            print(json.dumps(dict(family=family, high=high, low=low, fine=fine)))
        for edit, result in [("", high), ("initial=180mV", low), ("", high)]:
            path = "-" if cases else json.dumps(str(LATCH))
            cases.append(f"run{len(cases)} {path} --experiment {family} {edit}\n")
            expected.append(result)
    assert run("--stream", "--reuse", batch="".join(cases)) == expected


def ngspice(folder, label, deck, names):
    # Binary samples avoid the six significant digits of .measure output.
    raw = folder / (label+".raw")
    path = folder / (label+".cir")
    path.write_text(deck + "\n.save " + " ".join(names) + "\n.end\n")
    p = subprocess.run([options.ngspice, "-n", "-b", "-r", raw, path],
                       text=True, capture_output=True, timeout=30)
    assert p.returncode == 0, (deck, p.stdout, p.stderr)
    header, data = raw.read_bytes().split(b"Binary:\n", 1)
    info, variables = header.decode().split("Variables:\n")
    cols = [line.split()[1] for line in variables.splitlines()]
    assert cols == (["time"] if label == "tran" else []) + names, cols
    rows = list(struct.iter_unpack("d"*len(cols), data))
    assert len(rows) == int(info.split("No. Points:")[1].split()[0])
    assert all(math.isfinite(x) for row in rows for x in row)
    return rows


def reference(folder):
    body = RING.read_text().partition(".tran")[0] + ".options reltol=1e-6 abstol=1e-14 vntol=1e-9\n"
    [(current,)] = ngspice(folder, "op", body+"Vclamp q 0 .8\n.op", ["i(vclamp)"])
    # No Mirch output enters the reference trajectory. Seed Newton near
    # the clamped point, then check the actual initial voltage it found.
    deck = body + f"""Iq q 0 PWL(0 {current:.17g} 5p 0)
.nodeset v(q)=.8 v(a)=0 v(b)=.8
.tran .1p 2n 0 .1p"""
    rows = ngspice(folder, "tran", deck, ["v(q)", "i(vdd)"])
    assert rows[0][0] == 0 and rows[-1][0] == 2e-9
    close(rows[0][1], .8, 1e-7)
    rises, falls, charge = [], [], []
    for (a, u, i), (b, v, j) in pairwise(rows):
        assert b > a
        if u < .4 <= v or u > .4 >= v:
            (rises if v > u else falls).append(a+(b-a)*(.4-u)/(v-u))
        charge.append((b-a)*(i+j)/2)
    assert falls[0] < rises[0] < falls[1] < rises[1]
    return dict(i_q=current, rise=rises[0], next=rises[1], fall=falls[0], charge=math.fsum(charge))


def ring():
    with tempfile.TemporaryDirectory() as tmp:
        target = reference(Path(tmp))
    for edits in [(), ("tran.rtol=1e-5", "tran.maxstep=.5p")]:
        result = run(RING, *edits)
        assert result["a"] < 1e-6 and result["b"] > .799999
        for key, tol in dict(i_q=1e-12, rise=1e-13, fall=1e-13, next=1e-13, charge=2e-17).items():
            close(result[key], target[key], tol)
        if options.report:
            print(json.dumps(dict(edits=edits, mirch=result, ngspice=target)))


parser = argparse.ArgumentParser(description=__doc__)
for name in ("mirch", "osdi", "ngspice"):
    parser.add_argument(name, type=Path)
parser.add_argument("--report", action="store_true")
options = parser.parse_args()
latches()
ring()
