"""Check the moving phase margin and AC derivatives against resistor edits."""
from pathlib import Path
import hashlib
import json
import math
import subprocess
import sys
import tempfile

exe, model = map(lambda s: Path(s).resolve(), sys.argv[1:])
assert hashlib.sha256(model.read_bytes()).hexdigest() == "d57b9f93bcbb4bf03794ca35678670c728e3a6fb320a3beaf119cf6fe8f314a6"

with tempfile.TemporaryDirectory() as tmp:
    deck = Path(tmp)/"test.cir"
    deck.write_text("""Vp vp 0 15
Vn vn 0 -15
Vin in 0 0 ac 1
X1 in inv vp vn out TL072
Vprobe fb inv 0
Rf out fb 10k
Rg fb 0 10k
Rload out 0 10k
Cload out 0 1n
.include TL072.301
.ac dec 50 1 1G
.measure gain v(out) mag
.measure lag v(out) phase
""")
    deck.with_name("TL072.301").symlink_to(model)

    def run(*args):
        return json.loads(subprocess.check_output([exe, *args], timeout=20))

    def loop(*args):
        return run("stb", "--json", "--probe", "Vprobe", deck, *args)

    stab = loop("--wrt", "Rf.r")
    pm = stab["phase_margin_gradient"]["Rf.r"]
    ref = run("sensitivity", deck, "--json", "--wrt", "Rf.r")
    assert ref["stats"]["linearizations"] == 1 and ref["stats"]["points"] == 451
    for step in (1, .5):
        edits = [f"Rf.r={10000+sign*step}" for sign in (-1, 1)]
        low, high = [loop(edit)["phase_margin_deg"] for edit in edits]
        slope = (high-low)/(2*step)
        assert math.isclose(pm, slope, rel_tol=2e-6), (pm, slope)
        minus, plus = [run(deck, edit)["sweep"]["points"] for edit in edits]
        errors = dict(gain=0, lag=0)
        for center, a, b in zip(ref["sweep"]["points"], minus, plus, strict=True):
            assert a["value"] == b["value"] == center["value"]
            for name in errors:
                diff = b["results"][name]["value"]-a["results"][name]["value"]
                if name == "lag":
                    diff = math.remainder(diff, 360)
                adj = center["results"][name]["derivatives"]["Rf.r"]
                errors[name] = max(errors[name],abs(adj-diff/(2*step)))
        print(dict(step_ohm=step, pm_deg_per_ohm=pm, centered=slope, max_error=errors))
        assert errors["gain"] < 1e-9 and errors["lag"] < 1e-7
