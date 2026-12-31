"""Check nominal edits and physical values of native temperature-dependent passives."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


BINARY = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()


def run(deck, *args, code=None, edits=()):
    cmd = [BINARY, *args, "-", *edits]
    result = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=10)
    data = json.loads(result.stdout)
    if code is not None:
        assert result.returncode and data["error"]["code"] == code, (deck, args, data)
    else:
        assert result.returncode == 0, (deck, args, data, result.stderr)
    return data


def close(got, want, tol=2e-12):
    assert math.isclose(got, want, rel_tol=tol), (got, want)


def values(data):
    return {name: item["value"] for name, item in data["results"].items()}


def cards():
    deck = """.temp 125
.param x=2m
.model pad r (tnom=25 tc1=-1m tc2=1u)
.subckt pole p n a=1m
.model pad RES (tnom=25 tc1={a} tc2=1u)
.model film c (tce=.125 tnom=25)
R1 p n pad R=1k TC={x} dtemp=-10
C1 n 0 film 1n temp=15
.ends
X1 a b pole
R2 b 0 pad 1k
C2 a 0 C=1n tnom=25 tc1=1m tc2=2u
.op
"""
    a, b, c, d = run(deck, "--inspect")["devices"]
    assert a["model"] == "X1.pad" and a["temp"] == 115 and a["tnom"] == 25
    assert b["model"] == "X1.film" and b["temp"] == 15
    assert c["model"] == "pad" and a["nominal"] == c["nominal"] == 1000
    close(a["value"], 1188.1)
    close(b["value"], 1e-9/1.01**1.25)
    close(c["value"], 910)
    close(d["value"], 1.12e-9)
    with tempfile.TemporaryDirectory() as path:
        source = Path(path)/"cards.cir"
        source.write_text(deck)
        def edited(*edits):
            data = subprocess.check_output([BINARY, "--inspect", source, *edits], text=True, timeout=5)
            return json.loads(data)["devices"]
        a1, b1, c1, d1 = edited("X1.R1.tc1=0", "X1.C1.tce=-1", "R2.tc=2m", "C2.tnom=125")
        close(a1["value"], 1008.1)
        close(b1["value"], 1e-9*1.01**10)
        close(c1["value"], 1210)
        close(d1["value"], 1e-9)
    # Exponential law below and above the reference. The factor alone
    # overflows binary64 in the second case but the final product is finite.
    for r, tc in [(100, -1), (1e-300, 720)]:
        part, = run(f"R1 a 0 {r} tce={tc}\n.temp 127\n.op\n", "--inspect")["devices"]
        close(part["value"], math.exp(math.log(r)+100*tc*math.log1p(.01)))
    for line, code in [
        ("R1 a 0 1k tc1=-.02", "E_RANGE"),
        ("C1 a 0 1n tc2=-1m", "E_RANGE"),
        ("C1 a 0 1n tce=1e9", "E_RANGE"),
        ("R1 a 0 1k tce=-1e6", "E_RANGE"),
        ("C1 a 0 1n tc=1m tc1=1m", "E_DUPLICATE"),
        ("R1 a 0 1k tc1=0 tce=1", "E_MODEL"),
        ("R1 a 0 x 1k tc2=1u\n.model x r tce=1", "E_MODEL"),
        ("R1 a 0 1k tc=1m temp=30 dtemp=10", "E_MODEL"),
        ("C1 a 0 1n tc=1m dtemp=-500", "E_RANGE"),
        ("R1 a 0 1k tc=1m tnom=-273.15", "E_RANGE"),
        ("R1 a 0 1k tc1=1m rth=2", "E_FIELD"),
        ("C1 a 0 x 1n\n.model x r tc1=1m", "E_MODEL"),
    ]:
        run(line+"\n.temp 127\n.op\n", "--inspect", code=code)


FILTER = """.param ambient=125 base=1k slope=1m
.temp {ambient}
.model poly R (tnom=25 tc1={slope} tc2=1u)
.model film CAP (tnom=25 tc1=-2m)
R1 src out poly {base}
C1 out 0 film 1n
"""


def slopes():
    r, c = 1110., .8e-9
    tau = r*c
    ac = FILTER+f"""V1 src 0 ac 1
.ac freq={1/(math.tau*tau)}
.measure amp v(out) mag
"""
    tran = FILTER+f"""V1 src 0 1
.tran init=given to=2u maxstep=1n rtol=1e-7
.measure at_tau v(out) at={tau}
"""
    # At the pole the magnitude is 1/sqrt(2). At one time constant
    # the step reaches 1-1/e. Log derivatives coincide for R and C.
    for deck, name, value, log_slope, tol in [
        (ac, "amp", 2**-.5, -2**-1.5, 2e-12),
        (tran, "at_tau", 1-1/math.e, -1/math.e, 2e-6),
    ]:
        for flags in [(), ("--generic",)]:
            close(values(run(deck, *flags))[name], value, tol)
        result = run(deck, "sensitivity", "--json")
        assert result["parameters"] == {"R1.r": 1000, "C1.c": 1e-9}
        for field, nominal in result["parameters"].items():
            close(result["results"][name]["derivatives"][field]*nominal, log_slope, tol)
    charge = run(tran+".measure q i(C1) integral\n")
    close(values(charge)["q"], c * (1 - math.exp(-2e-6/tau)), 2e-6)
    op = FILTER+"""V1 src 0 1
R2 out 0 1110
.op
.measure tap v(out)
"""
    data = run(op, "sensitivity", "--json")
    close(data["results"]["tap"]["derivatives"]["R1.r"], -.25/1000)


def coefficient_gradients():
    deck = """.temp 125
.model poly R (tnom=25 tc1=1m tc2=1u)
.model film CAP (tnom=25 tce=-.25)
R1 src out poly 1k dtemp=10
C1 out 0 film 1n temp=110
V1 src 0 ac 1
.ac freq=100k
.measure amp v(out) mag
"""
    # Differentiate the RC pole. Temperature and reference-temperature
    # derivatives must cancel separately for each device.
    factor = 1 + 110*.001 + 110**2*1e-6
    x = math.tau*1e5*(1000*factor)*(1e-9*1.01**(-.25*85))
    slope = -x*x/(1+x*x)**1.5
    delta = (.001 + 2*110*1e-6)/factor
    for field, value, gain in [
        ("R1.r", 1000, .001), ("R1.tc1", .001, 110/factor), ("R1.tc2", 1e-6, 110**2/factor),
        ("R1.tnom", 25, -delta), ("R1.dtemp", 10, delta), ("C1.c", 1e-9, 1e9),
        ("C1.tce", -.25, 85*math.log1p(.01)), ("C1.tnom", 25, .25*math.log1p(.01)),
        ("C1.temp", 110, -.25*math.log1p(.01)),
    ]:
        data = run(deck, "sensitivity", "--json", "--wrt", field)
        assert data["parameters"] == {field: value}, data
        close(data["results"]["amp"]["derivatives"][field], slope*gain)


def periodic_noise():
    # One driven RC pole. A linear time-invariant circuit has no
    # sideband conversion. Its output density is the Johnson spectrum
    # times the squared transimpedance relative to DC.
    for ambient in (-40, 27, 125):
        for rise in (0, 12):
            deck = f"""V1 in 0 sin(0 1u 1Meg)
R1 in out 10k dtemp={rise}
C1 out 0 1p
.temp {ambient}
.tran to=5u
"""
            data = run(deck, "pss", "--warmup", "2u", "--period", "1u", "--probe", "out",
                       "--pnoise", "@all", "100k", "2", "--json")
            johnson = 4*1.380649e-23*(ambient+rise+273.15)*1e4
            expected = johnson/(1+(math.tau*1e5*1e4*1e-12)**2)
            close(data["pnoise"]["contribution_v2_per_hz"], expected, 1e-8)
    run(deck.replace("dtemp=12", "temp=25"), "--inspect", code="E_MODEL")


def noise():
    native = """V1 src 0 ac 1
R1 src tap 200
R2 tap 0 200
.temp -40
.ac freq=1k
.measure out v(tap) mag
"""
    typed = """net src, tap
V1 = V(src, 0, 0V, ac=1V)
R1 = R(src, tap, 200Ohm)
R2 = R(tap, 0, 200Ohm)
tone = ac(freq=1kHz, temperature=233.15K)
out = mag(tone.v(tap))
"""
    for deck, flags in ((native, ()), (typed, ("--mi",))):
        data = run(deck, "noise", "--input", "V1", *flags)
        close(data["resistor_kelvin"], 233.15)
        point, = data["results"]["out"]["points"]
        close(point["output_psd"], 4*1.380649e-23*233.15*100)
        close(point["gain_real"], .5)
    run(native.replace("200", "200 temp=25"), "--inspect", code="E_MODEL")
    run(native.replace("-40", "-274"), "--inspect", code="E_RANGE")

    deck = """I1 0 tap ac 1
R1 tap 0 1k tnom=25 tc1=1m
R2 tap 0 1k tnom=25 tc1=1m temp=25
C1 tap 0 1n
.temp 125
.ac freq=1k
.measure out v(tap) mag
"""
    for opts, t1, t2 in [((), 398.15, 298.15), (("--kelvin", "350"), 350., 350.)]:
        data = run(deck, "noise", "--input", "I1", "--band", "1k", "10k", "3", *opts)
        result = data["results"]["out"]
        if t1 != t2:
            assert data["local_resistor_kelvin"] == {"R2": t2}
            assert result["output_integration"] == "trapezoidal_psd_hz"
        else:
            assert result["output_integration"] == "passive_contour"
        for p in result["points"]:
            g = 1/1100 + 1/1000
            s = 4*1.380649e-23*(t1/1100 + t2/1000)
            close(p["output_psd"], s/(g*g + (math.tau*p["hz"]*1e-9)**2))
    run(deck, "noise", "--difference", "out", "out", "1u", code="E_NOISE_UNSUPPORTED")


def geometry():
    deck = """.subckt film a b l=10u w=5u
.model sheet R (rsh=100 narrow=.5u short=1u tc1=2m tnom=25 kf=1e-20 af=2)
.model cap C (cj=2m cjsw=1n narrow=1u short=2u tc2=2u tnom=25)
R1 a b sheet dtemp=0 w={w} l={l}
C1 a b cap l={l} w={w}
.ends
.temp 125
X1 p 0 film
I1 0 p 1m ac 1
.ac freq=100
.measure tap v(p) mag
"""
    # R uses two edge corrections, C uses one. Both active rectangles
    # measure 8 by 4 micrometres, with a perimeter of 24 micrometres.
    r, c, _ = run(deck, "--inspect")["devices"]
    close(r["value"], 240)
    close(r["noise_area"], 32e-12)
    close(c["value"], (64e-15+24e-15)*1.02)
    for hz in [100, 1e4]:
        data = run(deck.replace("freq=100", f"freq={hz}"), "noise", "--input", "I1", "--contributors")
        assert data["sources"] == ["X1.R1", "X1.R1.1overf"]
        point = data["results"]["tap"]["points"][0]
        thermal = 4*1.380649e-23*398.15/240
        close(point["input_psd"], thermal+1e-20*.001**2/(32e-12*hz))
    run(deck, "noise", "--difference", "tap", "tap", "1u", code="E_NOISE_UNSUPPORTED")
    run(deck.replace("w=5u", "w=1u"), "--inspect", code="E_RANGE")
    run(deck.replace(" w={w} l={l}", " w={w}"), "--inspect", code="E_MODEL")
    run(deck.replace("cj=2m", "cox=1m cj=2m"), "--inspect", code="E_DUPLICATE")
    run(deck.replace("R1 a b sheet", "R1 a b sheet r=1k"), "--inspect", code="E_MODEL")
    # Model-last is common in SPICE with a numeric or delimited value.
    same = """.model film CAP tc1=1m
.model poly RES tc1=-1m
.subckt pair p size=1k
Ra p 0 {size} poly
Ca p 0 1n film
.ends
X1 pad pair
Rb pad 0 1k poly
Cb pad 0 1n film
.temp 127
.op
"""
    a, b, c, d = run(same, "--inspect")["devices"]
    assert a["value"] == c["value"] == 900
    assert b["value"] == d["value"]
    close(b["value"], 1.1e-9)


def stream():
    # An ambient edit binds through the normal temperature laws. A user
    # parameter named temp still edits only that parameter.
    part = "R1 a 0 1k tnom=25 tc1=1m\n.op\n"
    for prefix in ("", ".temp -40\n", ".options temp=25\n"):
        close(run(prefix+part, "--inspect", edits=["TeMp=125"])["devices"][0]["value"], 1100)
    param = ".param temp=1k\n.temp 25\n"+part.replace("1k", "{temp}")
    close(run(param, "--inspect", edits=["temp=250"])["devices"][0]["value"], 250)
    circuit = FILTER+"""V1 src 0 ac 1
.ac freq=100k
.measure amp v(out) mag
"""
    edits = ["", "base=2k", "R1.r=3k", "C1.c=3n", "R1.tc1=2m", "R1.tc2=0",
             "C1.dtemp=12", "C1.tnom=-40", "ambient=-40", "slope=-.1",
             "slope=2m", "slope=2m ac.freq=80k", "ambient=25", "temp=25", "temp=-274",
             "temp=-40 ac.freq=80k", ""]
    with tempfile.TemporaryDirectory() as path:
        deck = Path(path)/"filter.cir"
        deck.write_text(circuit)
        request = "".join(f"{i} {'-' if i else deck} {edit}\n" for i, edit in enumerate(edits))
        process = subprocess.run([BINARY, "--batch", "--reuse"], input=request, text=True,
                                 capture_output=True, timeout=10)
        assert process.returncode == 1, process.stdout
        for row, edit in zip(map(json.loads, process.stdout.splitlines()), edits, strict=True):
            if edit in ("slope=-.1", "temp=-274"):
                assert row["error"]["code"] == "E_RANGE"
                continue
            fresh = subprocess.check_output([BINARY, deck, *edit.split()], text=True, timeout=5)
            close(values(row)["amp"], values(json.loads(fresh))["amp"])


if __name__ == "__main__":
    cards()
    slopes()
    coefficient_gradients()
    geometry()
    import process
    process.check(run,close,BINARY)
    noise()
    periodic_noise()
    stream()
