"""Replay Quecto V3 with a BSIM4 build and independent electrical checks."""
import cmath
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gauntlet import main, near, require

CASES = Path(__file__).resolve().parent / "cases"


def gate_current(test):
    # The original HB decks have no output requests. Keep the original
    # bias and waveforms, and add the same drain probe to the controls.
    control, = CASES.glob("08_control*")
    active, = CASES.glob("08_nit*")
    deck = test.work / "probe.cir"
    test.measure(control)
    code = test.invoke("run", active, refusal=("E_HB_ORDER", "return terminal"))
    measured = active.read_text().replace(".end", ".measure v v(d1) mag k=1\n.end")
    deck.write_text(measured.replace("harmonics=15", "harmonics=63"))
    test.invoke("run", deck, refusal=("E_HB_ORDER", "return terminal"))
    for change, target in ((("igcmod=1", "igcmod=0"), .47886499),
                           (("0.15 1g", "0.01 1g"), .043385571),
                           (("igcmod=1", "igcmod=1 pigcd=1"), .47886499)):
        deck.write_text(measured.replace(*change))
        near(change[1], test.measure(deck)["v"], target, 2e-7)
    clamped = "Vd1 d1 0 .7\nVd2 d2 0 .7\nVtail tail 0 .075\n"
    # The voltage is prescribed even when the gate current pulses.
    # Opposite phases on identical clamped devices cancel odd harmonics.
    meters = "".join(f".measure {pin}{part} i(Vin{pin}) {part} k=1\n"
                     for pin in ("p", "n") for part in ("real", "imag"))
    fixed = measured.replace(".hb", clamped+".hb").replace(".end", meters+".end")
    samples, currents = [], []
    for analysis in (".hb", ".hb samples=64"):
        deck.write_text(fixed.replace(".hb", analysis))
        row = test.invoke("run", deck)
        require(row["status"] == "ok", row)
        samples.append(row["stats"]["hb_samples"])
        y = {key: item["value"] for key, item in row["results"].items()}
        near("fixed drain", y["v"], 0, 1e-12)
        for part in ("real", "imag"):
            near("common gate current", y["p"+part]+y["n"+part], 0, 1e-12)
        currents.append(complex(y["preal"], y["pimag"]))
    # Independent adaptive Simpson integration in tests/rf/gate_clamp.c.
    target = complex(-95.302087114267, -107.324345075009)*1e-6
    near("fundamental error (A)", abs(currents[0]-target), 0, 1e-12)
    near("change on full quadrature (A)", abs(currents[0]-currents[1]), 0, 1e-12)
    require(samples[0] < samples[1], samples)

    # TONE uses cosine phase. Use the unmodified gate partition for
    # both a transient Fourier integral and a closed periodic orbit.
    time = (active.read_text().split(".hb")[0].replace("tone(", "sin(")
            .replace("1g 0)", "1g 0 0 90)").replace("1g 180)", "1g 0 0 270)"))
    deck.write_text(time+".tran 0.1p 8n\n.four 1g 9 v(d1)\n.end\n")
    transient = test.invoke("run", deck)
    require(transient["status"] == "ok", transient)
    fundamental = transient["results"]["four.v(d1)"]["harmonics"][0]["magnitude"]
    near("transient fundamental", fundamental, 1.5937662, 2e-5)
    deck.write_text(time+".tran 0.1p 8n\n.end\n")
    orbit = test.invoke("pss", deck, "--period", "1n", "--warmup", "6n", "--probe", "d1", "--wave")
    for field in ("scaled_residual", "scaled_correction"):
        require(0 <= orbit[field] <= 1, (field, orbit[field]))
    period = orbit["period_s"]
    wave = [(t, y*cmath.exp(-1j*math.tau*t/period)) for t, y in orbit["wave_s_v"]]
    coefficient = sum((b-a)*(x+y)/2 for (a, x), (b, y) in zip(wave, wave[1:]))/period
    near("periodic fundamental", 2*abs(coefficient), fundamental, 1e-6)
    return code


def check(i, test):
    if i == 8:
        return gate_current(test)
    # The two original astable files are byte-identical.
    path, = CASES.glob(f"{1 if i == 2 else i:02d}_*.cir")
    probe = test.work / "probe.cir"
    if i == 1:
        for edits in ((), ("tran.method=sdirk2",), ("tran.method=trap",)):
            row = test.invoke("run", path, *edits)
            require(row["status"] == "ok", row)
            if not edits:
                require(row["stats"]["steps"] < 20000, row["stats"])
            near("swing", row["results"]["vpp"]["value"], 4.97053069, 2e-6)
    elif i == 2:
        flags = "--warmup 80u --rise c1 2.5 --probe c1".split()
        for edits in ((), ("tran.rtol=1e-7", "tran.atol=1e-10")):
            row = test.invoke("pss", path, *flags, *edits)
            for field in ("scaled_residual", "scaled_correction"):
                require(0 <= row[field] <= 1, (field, row[field]))
            near("period (µs)", row["period_s"]*1e6, 32.476584, .00002)
            near("swing", row["ripple_pp_v"], 4.97053069, 2e-6)
        return "periodic"
    elif i == 3:
        options = "--warmup 2u --period 1u --probe out --pnoise @all 100k 2".split()
        row = test.invoke("pss", path, *options)
        johnson = 4*1.380649e-23*398.15*1e4
        expected = johnson/(1+(math.tau*1e5*1e4*1e-12)**2)
        near("V²/Hz", row["pnoise"]["contribution_v2_per_hz"], expected, 1e-23)
    elif i == 4:
        test.measure(path)
        fields = [(f"{n}{part}", n, part) for n in ("ifp", "ifn") for part in ("real", "imag")]
        meters = "".join(f".measure {q} v({n}) {part} k=-1 l=1\n" for q, n, part in fields)
        for body, target in [(1, (929.962526, 1448.689188)), (0, (965.454786, 1455.571662))]:
            text = path.read_text().replace("rbodymod=1", f"rbodymod={body}")
            probe.write_text(text.replace(".end", meters+".end"))
            result = test.measure(probe)
            for part, expected in zip(("real", "imag"), target):
                near(part+" (µV)", result["ifp"+part]*1e6, expected, .01)
                near("common mode", result["ifp"+part]+result["ifn"+part], 0, 1e-9)
    elif i == 5:
        ports = [x for k in range(1, 4) for x in ("--port", f"p{k},0,50")]
        data = test.work / "diplexer.s3p"
        data.write_text(test.invoke("ports", path, *ports, "--touchstone", raw=True))
        fit = test.invoke("channel", data, "--ohms", "50", "50", "50", "--name",
                          "05_channel_asym_3p_diplexer", "--max-error", ".02", "--dc", "extrapolate")
        require(0 <= fit["gain_bound"] <= 1+fit["passivity_tol"], fit["gain_bound"])
        for field in ("fit_error", "validation_error"):
            require(0 <= fit[field] < 1e-7, (field, fit[field]))
        for j, row in enumerate(fit["dc_s"]):
            for k, value in enumerate(row):
                near("DC open port", value, float(j == k), 1e-8)
        return "fit"
    elif i == 6:
        probe.write_text(test.invoke("import", path, "--emit", "run", raw=True))
        direct = test.measure(path)["v_at"]
        near("coupled windings", direct, -4.318991329, 3e-5)
        near("emitted voltage", test.measure(probe)["v_at"], direct, 1e-10)
    else:
        rows = test.invoke("step", path, "--json", raw=True).splitlines()
        require(len(rows) == 3, rows)
        for line, temp in zip(rows, (-40, 27, 125)):
            row = json.loads(line)
            require(row["status"] == "ok" and row["step"]["temp"] == temp, row)
            near("divider", row["results"]["vout"]["value"], 2.5, 1e-12)
    return "solved"


if __name__ == "__main__":
    raise SystemExit(main(__doc__, check, 8))
