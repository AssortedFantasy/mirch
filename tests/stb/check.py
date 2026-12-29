"""Return ratio, phase margin, ambiguous crossings and failure isolation."""
import hashlib
import json
import math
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


def recording():
    def request(*args, rows=None, ok=True):
        p = subprocess.run([MIRCH, *args], text=True, input=rows, capture_output=True, timeout=15)
        assert (p.returncode == 0) == ok, (args, p.stderr, p.stdout[:200])
        return json.loads(p.stdout)

    # Keep the original option order across edits and global options.
    prefix = ["--wrt", "Cc.c", "--probe", "Vloop"]
    suffix = ["--band", "1", "1Meg", "31", "--wrt", "Rz.r"]
    args = ["--stb", *prefix, *suffix]
    row = " ".join(["r", f'"{REGULATOR}"', "gm=.3m", *args]) + "\n"
    full = request("--record", "stb", *prefix, REGULATOR, "gm=.3m", "--seed", "37", *suffix)
    stream = request("--seed", "37", "--stream", "--record", rows=row)
    assert stream.pop("case") == "r" and stream == full
    record = full["record"]
    assert record["schema"] == "mirch.record.v1"
    assert record["request"]["analysis"] == args
    assert record["request"]["overrides"] == ["gm=.3m"] and record["request"]["seed"] == 37
    lite = request("stb", *prefix, "--record-inputs", REGULATOR, "gm=.3m", "--json", *suffix)
    assert lite["record"] == {"schema": "mirch.inputs.v1", "inputs": record["inputs"]}
    assert lite["record"] == request("--stream", "--record-inputs", rows=row)["record"]

    # The experiment and dialect describe the binding, while the modal
    # selector, zero-operand switch and checked quantities remain ordered.
    with tempfile.TemporaryDirectory(prefix="mirch record ") as tmp:
        path = Path(tmp) / "pair.mi"
        path.write_text("""net po, pf, no, nf
Vp = V(po, pf, 0V)
Vn = V(no, nf, 0V)
Rp = R(po, 0, 1kOhm)
Rn = R(no, 0, 1kOhm)
Cp = C(po, 0, 1uF)
Cn = C(no, 0, 1uF)
Gp = G(p=po, n=0, cp=pf, cn=0, value=2mS)
Gn = G(p=no, n=0, cp=nf, cn=0, value=2mS)
experiment loop {
  tone = ac(freq=1kHz)
  gain = mag(tone.v(po))
}
""")
        opts = ["--diff-probe", "Vp,Vn", "--common-mode", "--band", "10Hz", "10kHz", "21"]
        pair = request("stb", path, *opts, "--record", "--experiment", "loop")
        row = f'r "{path}" --experiment loop --stb {" ".join(opts)}\n'
        assert pair["record"] == request("--stream", "--record", rows=row)["record"]
        assert pair["record"]["request"]["analysis"] == ["--stb", *opts]
        assert pair["mode"] == "common" and abs(pair["phase_margin_deg"]-120) < 1e-7

    # A failure after binding must identify the experiment that failed.
    failed = request("stb", REGULATOR, "--probe", "Cc", "--record", ok=False)
    assert failed["solve"] == "not_run" and failed["error"]["code"] == "E_STB_PROBE"
    assert failed["record"]["request"]["analysis"] == ["--stb", "--probe", "Cc"]
    for args in (("--record", "--record-inputs"), ("--record-inputs", "--text"),
                 ("--text", "--record"), ("--text", "--json"),
                 ("--wrt", "--record"), ("--band", "1", "--record", "3"),
                 ("--record", "--osdi", "./missing.osdi", "--wrt", "Cc")):
        bad = request("stb", REGULATOR, "--probe", "Vloop", *args, ok=False)
        assert bad["error"]["code"] == "E_OPTION" and "record" not in bad

    # Let the solver check its installed model against the compiled-in digest
    # before testing the explicit binding of that same trusted file.
    module = MIRCH.parent / "models/ng/bsimcmg.osdi"
    if MIRCH.name == "mirch" and record["build"]["models"]["osdi"] and module.is_file():
        deck = BASE.replace(".ac freq", "Mload out 0 0 0 nf l=30n nfin=3\n"
                            ".model nf nmos (level=111)\n.ac freq")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cmg.cir"
            path.write_text(deck)
            implicit = request("stb", "--record", path, "--probe", "Vloop")
            explicit = request("--osdi", module, "stb", path, "--record", "--probe", "Vloop")
            streamed = request("--stream", "--record", rows=f'r "{path}" --stb --probe Vloop\n')
            assert implicit["record"] == explicit["record"] == streamed["record"]
            assert implicit["record"]["osdi"] == {
                "path": str(module), "sha256": hashlib.sha256(module.read_bytes()).hexdigest()}


def cross_coupled():
    # The feedback inputs draw no current. Equal and opposite controlled
    # output currents give Tdiff = gm (Zp + Zn), Tcommon = 0 even if Zp
    # and Zn differ. Turn both probes around to exchange their ends.
    probe = ("--diff-probe", "Vp,Vn")
    fields = ("--wrt", "Rp.r", "--wrt", "Cp.c")
    base = """Vp po pf 0
Vn no nf 0
Rp po 0 1k
Rn no 0 1k
Cp po 0 1u
Cn no 0 1u
Gp po 0 pf nf 1m
Gn no 0 nf pf 1m
.ac freq=1k
.measure x v(po) mag
.end
"""
    for rn, cn in [(1000, 1e-6), (1050, .95e-6)]:
        deck = base.replace("Rn no 0 1k", f"Rn no 0 {rn}").replace("Cn no 0 1u", f"Cn no 0 {cn}")
        for circuit in (deck, deck.replace("po pf", "pf po").replace("no nf", "nf no")):
            common = run(circuit, *probe, "--common-mode")
            assert common["phase_status"] == "unresolved" and common["gain_margin_db"] is None, common
            assert all(z["mag"] == 0 and z["phase_deg"] is None for z in common["points"]), common
            result = run(circuit, *probe, *fields)
            for z in result["points"]:
                s = 2j*math.pi*z["hz"]
                expected = 1e-3*(1/(1e-3 + s*1e-6) + 1/(1/rn + s*cn))
                assert abs(complex(z["real"], z["imag"]) - expected) < 1e-10*abs(expected), z
            slopes = result["phase_margin_gradient"]
            if rn == 1000:
                # Both arms contribute equally. Scaling both C moves
                # the crossing frequency but leaves its angle unchanged.
                assert abs(result["phase_margin_deg"] - 120) < 1e-8, result
                assert abs(slopes["Rp.r"]*1000 + 90/(math.pi*math.sqrt(3))) < 1e-8, slopes
                assert abs(slopes["Cp.c"]*1e-6) < 1e-8, slopes
            for field, value in (("Rp.r", 1000), ("Cp.c", 1e-6)):
                delta = 1e-5
                lo, hi = (run(circuit, *probe, f"{field}={value*(1+step)}")["phase_margin_deg"]
                          for step in (-delta, delta))
                fd = (hi-lo)/(2*delta)
                assert abs(slopes[field]*value - fd) < 1e-6, (field, slopes, fd)

    # Tiny but real common-mode transconductance must survive cancellation.
    weak = base.replace(".ac", "Gcp po 0 pf 0 1e-18\nGcn no 0 nf 0 1e-18\n.ac")
    for z in run(weak, *probe, "--common-mode")["points"]:
        expected = 1e-18/(1e-3 + 2j*math.pi*z["hz"]*1e-6)
        assert abs(complex(z["real"], z["imag"]) - expected) < 1e-8*abs(expected), z

    # The same common-mode drive also admits a particular solution with
    # an undetermined differential voltage. Reject the singular matrix.
    singular = base.replace(" 1k", " 1").replace(" 1m", " -.5").replace("Cp po 0 1u\nCn no 0 1u\n", "")
    failed = run(singular, *probe, "--common-mode", ok=False)
    assert failed["error"]["code"] == "E_SINGULAR", failed


def test():
    recording()
    cross_coupled()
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
    failed = run(flat.replace("1m", "-1m"), *probe, "--record", ok=False)
    assert failed["record"]["request"]["analysis"] == ["--stb", "--band", "1", "1Meg", "71", *probe]
    assert failed["solve"] == "failed" and "points" not in failed
    # Stay sensitive to resolved departures from -1 on either side.
    # The controlled source and resistance give T = gm * R.
    for gm in (-.00099999, -.00100001):
        near = run(flat.replace("1m", str(gm)), *probe)
        for point in near["points"]:
            assert abs(point["real"] - gm*1000) < 1e-14 and point["imag"] == 0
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
