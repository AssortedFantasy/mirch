"""Frequency axes, bias reuse, bad edits and a pole inside an AC sweep."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()


def run(args, text="", *, ok=True):
    p = subprocess.run([exe, *args], input=text, capture_output=True, text=True, timeout=15)
    assert p.returncode == (0 if ok else 1), (args, text, p.returncode, p.stderr, p.stdout[:800])
    return [json.loads(line) for line in p.stdout.splitlines()]


def close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=8e-13, abs_tol=1e-16), (actual, expected)


def points(row):
    assert row["status"] == row["solve"] == "ok", row
    axis = row["sweep"]
    assert axis["count"] == len(axis["points"]) == row["stats"]["points"]
    assert axis["source"] == "frequency" and axis["unit"] == "Hz"
    assert not row.get("results") and row["analysis"] == "ac"
    return axis["points"]


rc = """V1 a 0 ac 1
R1 a b 1k
C1 b 0 1n
.measure gain v(b) mag
.measure lag v(b) phase
"""
for spacing, expected in [
    ("DEC 2 1 50", [1, math.sqrt(10), 10, 10*math.sqrt(10)]),
    ("oct 2 1 7", [1, math.sqrt(2), 2, 2*math.sqrt(2), 4, 4*math.sqrt(2)]),
    ("lin 3 1 2", [1, 1.5, 2]),
    ("lin 2 1k 1Meg", [1e3, 1e6]),
    ("lin 1 3k 3k", [3000]),
    ("dec 1 0.1 10", [.1, 1, 10]),
]:
    [row] = run(["-"], rc+".ac "+spacing)
    for sample, hz in zip(points(row), expected, strict=True):
        close(sample["value"], hz)
        out = sample["results"]
        close(out["gain"]["value"], 1 / math.hypot(1, math.tau*hz*1e-6))
        close(out["lag"]["value"], -math.degrees(math.atan(math.tau*hz*1e-6)))

[response] = run(["--generic", "-"], rc+".ac dec 50 1 1G\n.measure amps i(C1) mag")
assert len(points(response)) == 451
for sample in points(response):
    out = sample["results"]
    close(out["amps"]["value"], out["gain"]["value"]*math.tau*sample["value"]*1e-9)
assert points(response)[-1]["value"] == 1e9

for bad in ("dec 0 1 10", "oct 1.5 1 10", "lin 1 1 2", "lin 2 2 2",
            "lin 3 0 1", "lin 3 1 1.0000000000000002", "lin 3 2 1", "dec -1 1 2",
            "dec 1 1", "dec 1 1 10 stray", "lin 100001 1 2", "dec 10000 1 1e10",
            "lin 100000 1 2 freq=1", "log 2 1 2", "dec 1 1 1e308"):
    [row] = run(["check", "--json", "-"], rc+".ac "+bad, ok=False)
    assert row["status"] == "invalid" and row["solve"] == "not_run", (bad, row)

# One-henry, one-farad parallel tank. At omega = 0.5 the response is 2j/3.
# At omega = 1 the two currents cancel for *every* voltage. No finite
# voltage can draw the imposed ampere. Keep the measured prefix.
tank = """I1 0 a ac 1
L1 a 0 1
C1 a 0 1
.ac lin 3 .07957747154594767 .238732414637843
.measure response v(a) imag
"""
[failed] = run(["-"], tank, ok=False)
assert failed["status"] == failed["solve"] == "failed" and failed["error"]["code"] == "E_SINGULAR"
assert failed["sweep"]["failed_point"] == 2 and failed["stats"]["points"] == 1
close(failed["sweep"]["failed_value"], 1/math.tau)
[first] = failed["sweep"]["points"]
close(first["results"]["response"]["value"], 2/3)
[missing] = run(["-"], rc+".ac lin 3 1 2\n.measure undefined v(a,a) phase", ok=False)
assert missing["status"] == "incomplete" and missing["solve"] == "ok"
assert len(missing["sweep"]["points"]) == 3
for sample in missing["sweep"]["points"]:
    assert sample["results"]["undefined"] == {"status": "undefined_phase", "unit": "deg"}
    assert sample["results"]["gain"]["status"] == "ok"

# Square-law device in saturation. gm = kp*(Vg-Vt) and Rout = 1 kOhm.
mos = """Vdd rail 0 3
Vg in 0 1 ac 1
Rd rail out 1k
Mx out in 0 0 nch w=1u l=1u
.model nch nmos (level=1 vto=.5 kp=1m lambda=0)
Cload out 0 1n
.param f=1k
.ac dec 2 {f} 1Meg
.measure inphase v(out) real
.measure quadrature v(out) imag
"""
checked = """net a, b
drive = V(a, 0, 0V, ac=1V)
feed = R(a, b, 1kOhm)
store = C(b, 0, 1nF)
tone = ac(band=oct(2, 1kHz, 4kHz))
gain = mag(tone.v(b))
"""
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"amp.cir"
    path.write_text(mos)
    rows = run(["--stream", "--reuse", "--record"],
               f"a {path}\nb - Vg.dc=1.2 f=10k\nc - ac.freq=1k\nd -\n", ok=False)
    assert rows[2]["status"] == "invalid" and rows[2]["error"]["code"] == "E_OVERRIDE"
    assert rows[0]["sweep"] == rows[3]["sweep"]
    for row, vg, start in [(rows[0], 1, 1e3), (rows[1], 1.2, 1e4)]:
        assert row["stability"]["status"] == "stable" and row["stats"]["linearizations"] == 1
        assert points(row)[0]["value"] == start
        assert points(row)[0]["newton"] == row["stats"]["newton"] > 0
        assert all(p["newton"] == 0 for p in points(row)[1:])
        for p in points(row):
            target = -(vg-.5)/(1+1j*math.tau*p["value"]*1e-6)
            close(p["results"]["inphase"]["value"], target.real)
            close(p["results"]["quadrature"]["value"], target.imag)
    [grad] = run(["sensitivity", "--json", path, "--wrt", "Rd.r"])
    assert grad["analysis"] == "sensitivity" and grad["stats"]["linearizations"] == 1
    assert grad["forward_newton"] == rows[0]["stats"]["newton"]
    for point in grad["sweep"]["points"]:
        target = -.5e-3/(1+1j*math.tau*point["value"]*1e-6)**2
        close(point["results"]["inphase"]["derivatives"]["Rd.r"], target.real)
        close(point["results"]["quadrature"]["derivatives"]["Rd.r"], target.imag)

    mi = Path(tmp)/"filter.mi"
    mi.write_text(checked)
    [grid, bad, restored] = run(["--stream", "--reuse"], f"a {mi}\nb - tone.freq=1kHz\nc -\n", ok=False)
    assert bad["status"] == "invalid"
    assert restored["sweep"] == grid["sweep"]
    assert [p["value"] for p in points(grid)][::2] == [1000, 2000, 4000]
    [inspect] = run(["inspect", "--experiment-only", mi])
    assert inspect["sweep"]["count"] == 5
    mi.write_text(checked.replace("1kHz", "1kOhm"))
    [bad] = run([mi], ok=False)
    assert bad["status"] == "invalid" and bad["error"]["code"] == "E_UNIT"
    mi.write_text(checked.replace("band=oct(2, 1kHz, 4kHz)", "freq=20Hz"))
    [one, many, bad, again] = run(["--stream", "--reuse", "--record"],
        f"a {mi} tone.freq=50Hz\nb - --ac oct 2 1kHz 4kHz\nc - --ac dec 0 1Hz 10Hz\nd - tone.freq=50Hz\n",
        ok=False)
    assert many["sweep"] == grid["sweep"]
    assert many["record"]["request"]["analysis"] == ["--ac", "oct", "2", "1kHz", "4kHz"]
    assert many["record"]["experiment"]["sweep"]["count"] == 5
    assert bad["status"] == "invalid"
    assert one["results"] == again["results"] and "sweep" not in again["record"]["experiment"]
    assert again["record"]["experiment"]["freq"] == 50
    for alias in ("ac.freq", "tone.freq"):
        [conflict] = run([mi, alias+"=50Hz", "--ac", "lin", "2", "1Hz", "10Hz"], ok=False)
        assert conflict["error"]["code"] == "E_OVERRIDE"
    [conflict] = run(["-", "AC.FREQ=5", "--ac", "lin", "2", "1", "10"], rc+".ac freq=3", ok=False)
    assert conflict["error"]["code"] == "E_OVERRIDE"
    [override] = run(["--ac", "oct", "2", "1kHz", "4kHz", mi])
    assert points(override) == points(grid)

# Port and noise commands inherit a requested deck grid when no explicit
# frequency option is present.
[ports] = run(["ports", "-", "--port", "x,0,50"], "R1 x 0 50\n.ac dec 1 1 100")
assert [p["hz"] for p in ports["points"]] == [1, 10, 100]
for p in ports["points"]:
    close(abs(complex(*p["s"][0][0])), 0)
[noise] = run(["noise", "-", "--input", "V1", "--observe", "gain"], rc+".ac oct 1 1 4")
assert [p["hz"] for p in noise["results"]["gain"]["points"]] == [1, 2, 4]

# A 1 V drive into 1 kOhm sends +1 mA through Vs. The affine current
# source injects three times that into a 2 kOhm load. H senses the same
# current, with the opposite voltage sign.
controlled = """Vin a 0 ac 1
Rin a x 1k
Vs x 0 0
F1 0 y POLY(1) Vs 0 3
Rload y 0 2k
H1 z 0 Vs -500
.ac oct 1 1 4
.measure y v(y) real
.measure z v(z) real
"""
for key, name, expected in [("Rload.r","y",.003), ("H1.gain","z",.001),
                            ("Rin.r","z",.0005)]:
    [answer] = run(["sensitivity","--json","--wrt",key,"-"], controlled)
    for point in answer["sweep"]["points"]:
        close(point["results"][name]["derivatives"][key], expected)
[answer] = run(["sensitivity","--json","--wrt","F1.gain","-"],
               controlled.replace("POLY(1) Vs 0 3","Vs 3"))
close(answer["sweep"]["points"][0]["results"]["y"]["derivatives"]["F1.gain"], 2.)

# A 2 V drive into a one-pole low-pass reaches unity at sqrt(3) / RC
# rad/s. The phase there is -60 degrees. Measure it on the same grid.
bode = """Vin in 0 ac 2
R1 in out 1k
C1 out 0 1n
.ac dec 200 1k 10Meg
.meas ac gain MAX vdb(out)
.meas ac ugbw WHEN vdb(out)=0
.meas ac lag FIND vp(out) WHEN vdb(out)=0 fall=1
.meas ac gain100 FIND v(out) mag AT=100k
.meas ac drop FIND vr(in,out) AT=100k
.meas ac imag FIND vi(out) AT=100k
.meas ac current FIND im(R1) AT=100k
.meas ac ampdb FIND idb(R1) AT=100k
.meas ac angle FIND ip(R1) AT=100k
.meas ac trace vdb(out)
"""
unity = math.sqrt(3)/(math.tau*1e-6)
response = 2/(1+1j*math.tau*.1)
for flags in ([], ["--generic"]):
    [row] = run([*flags, "-"], bode)
    assert set(row["sweep"]["points"][0]["results"]) == {"trace"}
    r = row["results"]
    close(r["gain"]["value"], 20*math.log10(2/math.hypot(1, math.tau*.001)))
    assert r["gain"]["unit"] == "dB" and r["gain"]["at_hz"] == 1e3
    crossing = r["ugbw"]
    assert crossing["crossings"] == 1 and crossing["unit"] == "Hz"
    assert crossing["bracket_hz"][0] < unity < crossing["bracket_hz"][1]
    assert abs(crossing["value"] / unity - 1) < 1e-5
    assert r["lag.when"] == crossing and r["lag"]["at_hz"] == crossing["value"]
    assert abs(r["lag"]["value"] + 60) < .001
    close(r["gain100"]["value"], abs(response))
    close(r["imag"]["value"], response.imag)
    current = (2-response)/1000
    close(r["drop"]["value"], current.real*1000)
    close(r["current"]["value"], abs(current))
    close(r["ampdb"]["value"], 20*math.log10(abs(current)))
    close(r["angle"]["value"], math.degrees(math.atan2(current.imag, current.real)))

# Series RLC. At half power the magnitude of the reactance equals R.
# There are two crossings separated by R/L rad/s.
resonator = """V1 a 0 ac 1
L1 a b 1m
C1 b c 1m
R1 c 0 1
.ac dec 200 10 10k
.meas ac width trig vm(c) val=.7071067811865476 rise=1 targ vm(c) val=.7071067811865476 fall=1
.meas ac upper when vm(c)=.7071067811865476 cross=last
.meas ac lower when v(c) mag=.7071067811865476 cross=1
.meas ac none find vp(c) when vm(c)=.7071067811865476 cross=3
.meas ac high max vm(c)
.meas ac low min vm(c)
.meas ac spread pp vm(c)
"""
[row] = run(["-"], resonator, ok=False)
r = row["results"]
assert row["status"] == "incomplete" and row["solve"] == "ok"
assert r["none"]["status"] == "no_crossing_in_window" and "value" not in r["none"]
assert all(r[name]["crossings"] == 2 for name in ("none.when", "lower", "upper"))
assert r["width.trig"]["value"] == r["lower"]["value"]
assert r["width"]["at_hz"] == r["upper"]["value"]
assert abs(r["width"]["value"] * math.tau / 1000 - 1) < 3e-5
close(r["spread"]["value"], r["high"]["value"]-r["low"]["value"])

# Resonance at the middle sample. The parallel tank reaches unity and
# the series trap shorts one side of a divider, leaving exactly half.
for network, level, near in [
    ("L1 b 0 {x}\nC1 b 0 {x}", 1, .99),
    ("R2 b c 10\nL1 c d {x}\nC1 d 0 {x}", .5, .5001),
]:
    tuned = "V1 a 0 ac 1\nR1 a b 10\n" + network.format(x=1/(1000*math.tau))
    [row] = run(["-"], tuned + f"""
.ac lin 3 500 1500
.meas ac up when vm(b)={level} rise=1
.meas ac down when vm(b)={level} fall=1
.meas ac last when vm(b)={level} cross=last
.meas ac first when vm(b)={near} cross=1
.meas ac second when vm(b)={near} cross=last
""", ok=False)
    r = row["results"]
    for name in ("up", "down", "last"):
        assert r[name] == {"unit": "Hz", "status": "no_crossing_in_window", "crossings": 0}
    assert r["first"]["crossings"] == r["second"]["crossings"] == 2
    assert r["first"]["value"] < 1000 < r["second"]["value"]

# A high-pass has a genuine crossing at an exact sample. Retain its
# arriving interval, including when the window stops at that sample.
cutoff = """V1 a 0 ac 1
C1 a b 0.00015915494309189535
R1 b 0 1
.ac lin 3 500 1500
.meas ac edge when vr(b)=.5 rise=1
.meas ac end when vr(b)=.5 cross=last to=1000
.meas ac start when vr(b)=.5 from=1000
"""
[row] = run(["-"], cutoff, ok=False)
r = row["results"]
assert r["edge"] == r["end"] and r["edge"]["crossings"] == 1
assert r["edge"]["value"] == 1000 and r["edge"]["bracket_hz"] == [500, 1000]
assert r["start"]["status"] == "no_crossing_in_window"

# A delay wraps the principal angle. Interpolating straight through zero
# would invent a crossing. Also check clipped endpoints and the Hz mean.
line = """V1 d 0 ac 1
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 50
.ac lin 4 200Meg 800Meg
.meas ac trace vup(b)
.meas ac bad when vp(b)=0
.meas ac good when vup(b)=-180
.meas ac turn find vp(b) at=500Meg
.meas ac mean avg vup(b) from=250Meg to=600Meg
.meas ac first max vup(b) from=250Meg
"""
[row] = run(["-"], line, ok=False)
r = row["results"]
assert r["bad"]["status"] == "phase_wrap" and "value" not in r["bad"]
close(r["good"]["value"], 5e8)
close(abs(r["turn"]["value"]), 180)
close(r["mean"]["value"], -153)
close(r["first"]["value"], -90)
for p in row["sweep"]["points"]:
    close(p["results"]["trace"]["value"], -360e-9*p["value"])

[row] = run(["-"], rc + """.ac dec 1 1 50
.meas ac end find vm(b) at=50
.meas ac flat when vm(a)=1
.meas ac zero min vdb(a,a)
""", ok=False)
for name, reason in (("end", "outside_sampled_band"), ("flat", "ambiguous_crossing"),
                     ("zero", "undefined_db")):
    assert row["results"][name]["status"] == reason and "value" not in row["results"][name]

[failed] = run(["-"], tank+".meas ac peak max vm(a)", ok=False)
assert failed["solve"] == "failed" and "results" not in failed and failed["sweep"]["failed_point"] == 2
for bad in ("max vp(a) from=1 to=0", "find vdb(b) at=200", "when vm(b)=1 cross=0",
            "when vm(b)=1 fall=1 rise=1", "rms vm(a)", "find vdb(a) when vm(b)=1 level=2"):
    [row] = run(["-"], rc+".ac lin 3 1 100\n.meas ac test "+bad, ok=False)
    assert row["status"] == "invalid", bad

[sensitivity] = run(["sensitivity", "--json", "--wrt", "R1.r", "-"],
                    rc+".ac freq=100k\n.meas ac db vdb(b)")
slope = sensitivity["results"]["db"]["derivatives"]["R1.r"]
close(slope, -20/math.log(10) * (math.tau*.1)**2 / (1+(math.tau*.1)**2) / 1000)

# The same matched line with twice the drive has unit gain at every
# frequency. Roundoff around 0 dB used to give a spurious 242.857 MHz hit.
flat = line.split(".ac lin")[0].replace("ac 1", "ac 2")
for trace, threshold in (("vdb(b)", 0), ("vm(b)", 1)):
    [row] = run(["-"], flat+f".ac lin 4 100Meg 400Meg\n.meas ac edge when {trace}={threshold}", ok=False)
    assert row["results"]["edge"] == {"unit": "Hz", "status": "ambiguous_crossing"}

# Checked phasors share the projection and nearest-turn implementation.
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"delay.mi"
    path.write_text("""net d, a, b
vin = V(d, 0, 0V, ac=1V)
send = R(d, a, 50Ohm)
line = T(a, 0, b, 0, z0=50Ohm, td=1ns)
load = R(b, 0, 50Ohm)
tone = ac(band=lin(4, 200MHz, 800MHz))
loss = db(tone.v(b))
angle = unwrapped(tone.v(b))
""")
    [grid] = run([path])
    for p in points(grid):
        assert p["results"]["loss"]["unit"] == "dB"
        close(p["results"]["loss"]["value"], 20*math.log10(.5))
        close(p["results"]["angle"]["value"], -360e-9*p["value"])
