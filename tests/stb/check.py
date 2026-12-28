"""Return ratio, phase margin, ambiguous crossings and failure isolation."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
REGULATOR = ROOT / "bench/stb/regulator.cir"

BASE = """* Resonance can produce two unity crossings
Vloop out fb 0
Gfb out 0 fb 0 2m
R1 out 0 1k
C1 out 0 1u
Iac 0 out 0 ac 123
.ac freq=1k
.measure x v(out) mag
.end
"""


def run(deck, *args, ok=True):
    p = subprocess.run([MIRCH, "stb", "--json", "-", "--band", "1", "1Meg", "71", *args],
                       input=deck, text=True, capture_output=True, timeout=10)
    assert (p.returncode == 0) == ok, (args, p.stderr, p.stdout[:200])
    row = json.loads(p.stdout)
    assert (row["solve"] == "ok") == ok, row
    return row


def test():
    subprocess.run([sys.executable, ROOT / "bench/stb/check.py", "--mirch", MIRCH], check=True)
    probe = ("--probe", "Vloop")
    grid = BASE.replace(".ac freq=1k", ".ac dec 10 1 1Meg")
    result = json.loads(subprocess.check_output([MIRCH, "stb", "--json", "-", *probe, "--wrt", "R1.r"],
                                                input=grid, text=True))
    assert len(result["points"]) == 61 and abs(result["phase_margin_deg"] - 120) < 1e-7
    assert result["phase_margin_gradient"]["R1.r"] < 0
    assert run(grid, *probe, ok=False)["error"]["code"] == "E_STB_FREQ"
    resonant = BASE.replace("R1 out", "L1 out 0 100m\nR1 out")
    r = run(resonant, *probe, "--wrt", "R1.r")
    assert r["unity_status"] == "multiple" and r["unity_hz"] is None
    assert r["phase_margin_deg"] is None and r["phase_margin_gradient"] is None
    assert [x["direction"] for x in r["unity_crossings"]] == ["rising", "falling"]
    r = run(BASE.replace("fb 0 2m", "fb 0 -2m"), *probe)
    assert r["polarity"] == "positive" and r["stability"]["status"] == "unstable"
    assert abs(r["phase_margin_deg"] + 60) < 1e-8
    flat = BASE.replace("2m", "1m").replace("C1 out 0 1u\n", "")
    r = run(flat, *probe)
    assert r["unity_status"] == "flat" and r["unity_hz"] is None
    # With no loop a residual of order 1e-20 can have arbitrary phase.
    passive = BASE.replace("Gfb out 0 fb 0 2m", "R2 fb 0 1k")
    r = run(passive, *probe)
    assert r["phase_status"] == "unresolved" and r["gain_margin_db"] is None
    assert all(p["phase_deg"] is None and p["db"] is None for p in r["points"])
    # A singular loop must fail rather than be reported as having no crossover.
    failed = run(flat.replace("1m", "-1m"), *probe, ok=False)
    assert failed["solve"] == "failed" and "points" not in failed
    for deck, opts in [(BASE.replace("fb 0\n", "fb 1\n"), probe),
                       (BASE.replace("fb 0\n", "fb 0 ac 1\n"), probe),
                       (BASE, ("--probe", "Gfb")), (BASE, ()), (BASE, (*probe, "--common-mode")),
                       (BASE, ("--diff-probe", "Vloop,Vloop")), (BASE, (*probe, "--wrt", "R1.w")),
                       (BASE, (*probe, "--wrt", "R1.r", "--wrt", "r1.R")),
                       (BASE, (*probe, "--band", "1", "10", "10"))]:
        assert run(deck, *opts, ok=False)["solve"] == "not_run"

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "case.cir"
        path.write_text(BASE)
        opts = "--stb --probe Vloop --band 1 1Meg 21 --wrt R1.r"
        rows = f"orig {path}\nloop - {opts}\nbad - --stb --probe R1\nagain -\n"
        p = subprocess.run([MIRCH, "--stream", "--reuse", "--record"], input=rows,
                           capture_output=True, text=True, timeout=15)
        before, loop, bad, after = map(json.loads, p.stdout.splitlines())
        assert loop["record"]["request"]["analysis"] == opts.split()
        assert loop["analysis"] == "stb" and abs(loop["phase_margin_deg"] - 120) < 1e-7
        assert bad["solve"] == "not_run" and before["results"] == after["results"]

    text = subprocess.check_output([MIRCH, "stb", REGULATOR, "--text", *probe,
                                    "--band", "1", "1Meg", "41"], text=True)
    assert "Phase margin" in text and "Gain margin" in text and "negative" in text


if __name__ == "__main__":
    test()
