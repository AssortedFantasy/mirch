"""Two six-stage paths. The large second load compensates an earlier launch."""
import json
import subprocess
import sys
from pathlib import Path

binary = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"


def run(extra):
    deck = Path(__file__).with_suffix('.cir').read_text()
    lines = deck.splitlines()[:-1] + extra + [".end", ""]
    p = subprocess.run([binary, "--logic", "--race", "tx,ty", "-"],
                       input="\n".join(lines), text=True, capture_output=True)
    assert p.returncode == 0, (p.stdout, p.stderr)
    return measured_gap(json.loads(p.stdout))


def measured_gap(result):
    assert result["stats"]["method"] == "logic-radau", result
    r = result["results"]
    # A separately refined generic solve gave ty-tx = +0.9994 fs.
    gap = r["ty"]["value"] - r["tx"]["value"]
    assert abs(gap - 0.9994e-15) < .06e-15, result
    return gap


assert run([]) == run([".measure tz v(x4) rise=1 level=.9"])

# A different case changes both the probe and the refinement it triggers.
# The same raw --race argument must bind anew on every request.
native = Path(__file__).with_suffix(".cir")
checked = Path(__file__).with_suffix(".mi")
plan = f'native "{native}"\nchecked "{checked}"\nfrozen -\nagain "{native}"\n'
for pair in ("tx,ty", "tX,ty"):
    p = subprocess.run([binary, "--logic", "--race", pair, "--stream", "--reuse", "--record"],
                       input=plan, text=True, capture_output=True, timeout=10)
    assert p.returncode == int(pair == "tX,ty"), (p.stdout, p.stderr)
    replies = [json.loads(line) for line in p.stdout.splitlines()]
    assert [r["case"] for r in replies] == ["native", "checked", "frozen", "again"]
    for r in replies:
        if pair == "tX,ty" and r["case"] in ("checked", "frozen"):
            assert r["solve"] == "not_run" and "tX" in r["error"]["message"], r
        else:
            measured_gap(r)
            assert r["record"]["request"]["races"] == [pair], r

# Both spellings can participate in distinct races on the same checked deck.
measured_gap(json.loads(subprocess.check_output(
    [binary, "--logic", "--race", "TX,tx", "--race", "tx,ty", checked], timeout=10)))

# Check requests even for a topology with no local timing solver.
prebias = native.parents[1] / "prebias" / "bipolar.cir"
for pair in ("missing,up", "bit,up", ",up", "up,up,bit", "up,UP"):
    p = subprocess.run([binary, "--logic", "--race", pair, prebias,
                        "--ask", "up v(q) rise=1 level=.5"],
                       capture_output=True, text=True, timeout=10)
    r = json.loads(p.stdout)
    assert p.returncode and r["status"] == "invalid" and r["solve"] == "not_run", r
    assert r["error"]["code"] == "E_MEASURE", r
