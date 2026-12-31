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


def run(deck, *args, ok=True, deck_grid=False):
    band = [] if deck_grid else ["--band", "1", "1Meg", "71"]
    p = subprocess.run([MIRCH, "stb", "--json", "-", *band, *args],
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


def equal_responses():
    # The sense resistors have zero drop under common drive. The feedback
    # inputs each have a 10k load. Add a transconductance across the
    # probes to turn a zero return ratio into a twofold DC gain.
    arms = """Rp po 0 10k
Rn no 0 10k
Cp po 0 1p
Cn no 0 1p
Rcp po cm 10k
Rcn no cm 10k
Gcp po 0 cm 0 1m
Gcn no 0 cm 0 1m
Vp po pf 0
Vn no nf 0
Rfp pf 0 10k
Rfn nf 0 10k
.ac freq=10
"""
    for gm in (0, .0024):
        extra = f"Gp po 0 pf 0 {gm}\nGn no 0 nf 0 {gm}\n" if gm else ""
        report = run(extra + arms, "--diff-probe", "Vp,Vn", "--common-mode")
        assert report["dc_status"] == "ok"
        assert report["polarity"] == ("negative" if gm else "indeterminate")
        for point in report["points"]:
            expected = gm / (.0012 + 2j*math.pi*point["hz"]*1e-12)
            assert abs(complex(point["real"], point["imag"]) - expected) < 1e-13, point
            if not gm:
                assert point["phase_deg"] is None, point

    # A buffered monitor has no effect on the loop. At this load its
    # nonzero drop rounds away in the high words of the solution.
    monitor = "Ebuf a 0 cm 0 1\nRtop a b 1\nRbottom b 0 1e19\n"
    observed = run(arms + monitor, "--diff-probe", "Vp,Vn", "--common-mode")
    assert all(p["mag"] < 1e-13 and p["phase_deg"] is None for p in observed["points"])

    # In common mode a resistor between sense nodes carries no current,
    # so each probe sees a single gm stage. In differential mode each
    # input sees half the bridge resistance to virtual ground.
    pair = """Vp po pf 0
Vn no nf 0
Rp po 0 1k
Rn no 0 1k
Cp po 0 1u
Cn no 0 1u
Gp po 0 pf 0 2m
Gn no 0 nf 0 2m
Rtail pf nf 500
.ac freq=1k
"""
    for flags, load in ((["--common-mode"], 0), ([], 2/500)):
        report = run(pair, "--diff-probe", "Vp,Vn", *flags)
        assert abs(report["dc_return_ratio"] - .002/(.001+load)) < 1e-13, report
        for point in report["points"]:
            expected = .002/(.001 + load + 1j*math.tau*point["hz"]*1e-6)
            assert abs(complex(point["real"], point["imag"]) - expected) < 1e-12, point

    # Unloaded followers drive no current at DC. A load on the middle
    # section halves the gain and changes its pole.
    loop = """Vin in 0 ac 1
G1 n1 0 fb in 1
R1 n1 0 10
C1 n1 0 15.9154943u
E2 n2 0 n1 0 1
R2 n2 y 1k
C2 y 0 15.9154943n
E3 n3 0 y 0 1
R3 n3 out 1k
C3 out 0 15.9154943n
Vloop out fb 0
.ac freq=1k
"""
    for load in (0, 1):
        extra = "Rload y 0 1k\n" if load else ""
        report = run(loop + extra, "--probe", "Vloop")
        assert report["dc_status"] == "ok" and report["polarity"] == "negative", report
        assert abs(report["dc_return_ratio"] - 10/(1+load)) < 1e-13, report
        for point in report["points"]:
            q = 2j*math.pi*point["hz"]*15.9154943e-6
            expected = 10 / ((1+10*q)*(1+load+q)*(1+q))
            assert abs(complex(point["real"], point["imag"]) - expected) < 1e-12, point


def voltage_feedback():
    # An ideal output absorbs the shunt injection without developing
    # voltage. Reversing the probe moves that current through the probe.
    for ends in ("out fb", "fb out"):
        for series in (0, 1):
            source = "Rser amp out 1\nEamp amp" if series else "Eamp out"
            deck = f"""Vloop {ends} 0
R1 fb mid 1k
C1 mid tap 1u
R2 tap 0 1k
C2 tap 0 1u
{source} 0 tap 0 3.5
.ac dec 40 1 100k
"""
            result = run(deck, "--probe", "Vloop", deck_grid=True)
            d = series/1000
            for point in result["points"]:
                q = 1j*math.tau*point["hz"]*1e-3
                expected = -3.5*q/(1+(3+d)*q+(1+d)*q*q)
                assert abs(complex(point["real"], point["imag"])-expected) < 1e-12, point
            assert math.isclose(result["phase_crossover_hz"], 1e3/math.tau/math.sqrt(1+d))
            assert math.isclose(result["gain_margin_db"], 20*math.log10((3+d)/3.5))

    # At DC the common gain is independent of the bridge. In differential
    # mode each side sees the bridge's half resistance to virtual ground.
    # Unequal capacitors break the equality at nonzero frequencies.
    pair = """Ed vd 0 nn np .5
Ec vc 0 np 0 .5
Ec2 vc2 vc nn 0 .5
Ediff dop 0 vd 0 20
Ecommon cop 0 vc2 0 -.5
Ep op cop dop 0 1
En on cop dop 0 -1
Rp op fp 1k
Cp fp 0 16n
Rn on fn 1k
Cn fn 0 21n
Rcc fp fn 4k
Vp fp np 0
Vn fn nn 0
.ac dec 10 100 1Meg
"""
    for flags, gain in ((["--common-mode"], .5), ([], 20/1.5)):
        result = run(pair, "--diff-probe", "Vp,Vn", *flags, deck_grid=True)
        assert result["dc_status"] == "ok" and result["polarity"] == "negative", result
        assert math.isclose(result["dc_return_ratio"], gain, rel_tol=1e-14), result


def coupled_and_delayed():
    transformer = """V1 in 0 0
E1 out 0 in fb 50
R1 out p1 10
L1 p1 0 1m
L2 s1 0 1m
K1 L1 L2 0.8
Vloop s1 fb 0
R2 fb 0 100
.ac dec 20 10 10meg
.end
"""
    line = """V1 in 0 0
E1 out 0 in fb 100
Ro out p1 50
T1 p1 0 p2 0 z0=50 td=1n
Vloop p2 fb 0
Rfb fb 0 50
.ac dec 20 1meg 1g
.end
"""
    def loop(deck, *args, ok=True):
        return run(deck, "--probe", "Vloop", *args, deck_grid=True, ok=ok)

    # The transformer crosses twice. The matched line has constant gain 50.
    for deck, field, status in ((transformer, "K1.k", "multiple"), (line, "T1.td", "none_in_band")):
        r = loop(deck, "--wrt", field)
        assert r["unity_status"] == status and r["phase_margin_gradient"] is None, r
    for deck, field in ((transformer, "K1.td"), (line, "T1.k")):
        assert loop(deck, "--wrt", field, ok=False)["error"]["code"] == "E_OPTION"

    def check(deck, fields):
        r = loop(deck, *(arg for field in fields for arg in ("--wrt", field)))
        slopes = r["phase_margin_gradient"]
        assert r["gradient_method"] == "coupled_adjoint" and list(slopes) == list(fields), r
        for field, value in fields.items():
            step = value * 1e-5
            lo, hi = (loop(deck, f"{field}={value+d}")["phase_margin_deg"] for d in (-step, step))
            fd = (hi-lo)/(2*step)
            assert math.isclose(slopes[field], fd, rel_tol=1e-6), (field, slopes, fd)
        return slopes

    # At |T|=1, cos(arg T) = (R1 L2 + R2 L1)/(50 R2 M), M = k sqrt(L1 L2).
    # Isolate the falling root. Reversing both k and a winding preserves T.
    falling = transformer.replace("20 10 10meg", "20 100 10meg")
    cos_phase = (10 + 100)/(50 * 100 * .8)
    expected = -math.degrees(cos_phase/(.8 * math.sqrt(1-cos_phase**2)))
    for k in (.8, -.8):
        deck = falling if k > 0 else falling.replace("L2 s1 0", "L2 0 s1").replace("0.8", "-0.8")
        slopes = check(deck, {"K1.k": k, "L1.l": 1e-3})
        assert math.isclose(slopes["K1.k"], expected * .8/k, rel_tol=1e-9), slopes

    # With a matched source and shunt C, T = 50 exp(-s td)/(1 + s 25 C).
    # Mismatch the source as well so that changing td moves the crossing.
    loaded = line.replace(".ac dec", "Cload fb 0 2n\n.ac dec")
    slopes = check(loaded, {"T1.td": 1e-9, "T1.z0": 50})
    unity = math.sqrt(50**2 - 1)/(2*math.pi*25*2e-9)
    assert math.isclose(slopes["T1.td"], -360 * unity, rel_tol=1e-9), slopes
    check(loaded.replace("z0=50", "z0=75"), {"T1.td": 1e-9, "T1.z0": 75})


def test():
    coupled_and_delayed()
    recording()
    equal_responses()
    voltage_feedback()
    cross_coupled()
    subprocess.run([sys.executable, ROOT / "bench/stb/check.py", "--mirch", MIRCH], check=True)
    probe = ("--probe", "Vloop")
    grid = BASE.replace(".ac freq=1k", ".ac dec 10 1 1Meg")
    result = run(grid, *probe, "--wrt", "R1.r", deck_grid=True)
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
