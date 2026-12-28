"""Exercise measured DC with genuinely undetermined stack voltages."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bench" / "logic"))
import adder


def run(binary):
    # Every input vector on the existing 4x4 Wallace multiplier. Keep
    # every load but leave the internal initial charge unspecified.
    circuit = adder.Case(4, "dense", multiply=True)
    lines = []
    for line in circuit.core():
        if line.startswith("C"):
            line = line.split(" ic=")[0]
        elif line.startswith(("Va", "Vb")):
            line = line.split(" pwl")[0] + " 0"
        lines.append(line)
    lines.append(".op")
    lines.extend(f".measure {name} v({name})" for name in circuit.pins)
    lines.append(".measure supply i(Vdd)")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "multiply.cir"
        path.write_text("\n".join(lines) + "\n")
        cases = []
        for a in range(16):
            for b in range(16):
                edits = [f"V{port}{bit}.dc={1.8*((word >> bit) & 1)}"
                         for port, word in zip("ab", (a,b)) for bit in range(4)]
                cases.append(f'{a}x{b} "{path if not cases else "-"}" ' + " ".join(edits))
        proc = subprocess.run([binary, "--stream", "--reuse"], input="\n".join(cases) + "\n",
                              capture_output=True, text=True, timeout=20)
        assert proc.returncode == 0, proc.stderr[:800]
        assert len(proc.stdout.splitlines()) == 256
        for i, line in enumerate(proc.stdout.splitlines()):
            row = json.loads(line)
            a, b = divmod(i, 16)
            assert row["case"] == f"{a}x{b}" and row["status"] == "ok", row
            expected = {name: 1.8*((a*b >> bit) & 1) for bit, name in enumerate(circuit.pins)}
            expected["supply"] = 0
            assert expected == {k: r["value"] for k, r in row["results"].items()}, row
            stats = row["stats"]
            assert stats["newton"] == 0 and stats["method"] == "op-cutoff", stats
            assert stats["dc_floating"] and all(n.startswith("m") for n in stats["dc_floating"])

    # Now drive the same multiplier from 0*0 to 15*15 with no capacitor
    # ICs. The directed and monolithic solvers must start with the same
    # neutral charges. At 3 ns, before the next launch, 225 is 11100001.
    waveform = [line.split(" ic=")[0] for line in circuit.core()]
    waveform.append(".tran to=3n")
    waveform.extend(f".measure {name} v({name}) at=3n" for name in circuit.pins)
    starts = []
    for options in (["--logic", "-"], ["-", "tran.method=bdf"]):
        proc = subprocess.run([binary, *options], input="\n".join(waveform)+"\n",
                              capture_output=True, text=True, timeout=20)
        row = json.loads(proc.stdout)
        assert row["status"] == "ok", row
        start = row["stats"]["stack_start"]
        assert start["assumption"] == "zero_net_charge" and len(start["nodes"]) == 36
        starts.append(start["nodes"])
        for i, pin in enumerate(circuit.pins):
            predicted = 1.8*((225 >> i) & 1)
            assert abs(row["results"][pin]["value"]-predicted) < 1e-5, (pin, row)
        if options[0] == "--logic":
            assert row["stats"]["method"] == "logic-radau"
    assert starts[0] == starts[1]

    # Complement the polarity, retain an unavailable differential probe.
    nor = """Vdd hi 0 1.8
Va a 0 1.8
Vb b 0 1.8
.model nf nmos (vto=.45)
.model pf pmos (vto=-.45)
M1 out a 0 0 nf
M2 out b 0 0 nf
M3 out a mid hi pf
M4 mid b hi hi pf
.op
.measure y v(out)
.measure drop v(hi,mid)
.measure leak i(M4)
"""
    def solve(deck):
        proc = subprocess.run([binary, "-"], input=deck, capture_output=True, text=True, timeout=5)
        return json.loads(proc.stdout)

    row = solve(nor)
    assert row["status"] == "incomplete" and row["stats"]["dc_floating"] == ["mid"], row
    assert row["results"]["y"]["value"] == row["results"]["leak"]["value"] == 0, row
    assert row["results"]["drop"] == {"unit": "V", "status": "undetermined_dc"}, row
    # Physical leakage fixes the voltage, even on a 1 TOhm path.
    row = solve(nor + "Rpath mid 0 1t\n")
    assert row["status"] == "ok" and row["results"]["drop"]["value"] == 1.8, row
    assert "dc_floating" not in row["stats"], row
    # A free gate controlling another terminal or a measured algebraic
    # node cannot use the DC witness. With storage, check the neutral
    # convention against a capacitor to the high rail and a grounded one.
    for deck in (nor + "M5 out mid 0 0 nf\n", nor.split(".op")[0] + ".tran to=1n\n.measure v v(mid) at=0\n"):
        row = solve(deck)
        assert row["solve"] == "failed" and row["error"]["code"] == "E_SINGULAR", row
    for pin, expected in [("0", 0), ("hi", 1.8)]:
        row = solve(nor.split(".op")[0] + f"Cmid mid {pin} 1p\n.tran to=1n\n.measure v v(mid) at=0\n")
        assert row["status"] == "ok" and row["results"]["v"]["value"] == expected, row
        assert row["stats"]["stack_start"]["assumption"] == "zero_net_charge"


if __name__ == "__main__":
    run(sys.argv[1])
