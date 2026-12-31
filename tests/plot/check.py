"""Check standalone plot data, measurements, gaps and incompatible inputs."""
import base64
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import sys
import tempfile

MIRCH = Path(sys.argv[1]).resolve()
ROOT = Path(__file__).resolve().parents[2]


def run(*args, code=0, stdin=None):
    p = subprocess.run([MIRCH, *args], input=stdin, text=True, capture_output=True, timeout=10)
    assert p.returncode == code, (args, p.stdout[:200], p.stderr[:400])
    return p.stderr if code == 2 else p.stdout


def unpack(values):
    return [v[0] for v in struct.iter_unpack("<d", base64.b64decode(values, validate=True))]


def plot(path, *args):
    result = Path(run("plot", path, *args).strip())
    assert result.is_file(), result
    text = result.read_text()
    raw = re.search(r'<script type="application/json" id="data">(.*?)</script>', text)
    assert raw and "<" not in raw[1]
    return json.loads(raw[1])


assert "--only" in run("--help", "plot")
with tempfile.TemporaryDirectory(prefix="mirch plot ") as tmp:
    folder = Path(tmp)
    trace = folder / "step.csv"
    run("run", ROOT/"examples/filter.mi", "--experiment", "charge", "--trace", trace)
    data = plot(trace, "--only", "v(out)")
    assert data["axis"] == ["time", "s", False]
    g, = data["groups"]
    x = unpack(g["x"])
    signal, = g["traces"]
    assert signal["name"] == "v(out)" and signal["unit"] == "V"
    # RC response with tau=1 us. Check every adaptive sample.
    y = unpack(signal["y"])
    assert x[0] == y[0] == 0 and len(x) == len(y) and x[-1] == 5e-6
    assert max(abs(v+math.expm1(-t/1e-6)) for t, v in zip(x, y)) < 3e-5
    before = trace.read_bytes()
    assert "exists" in run("plot", trace, "-o", trace, code=2).lower()
    assert trace.read_bytes() == before

    # Two samples one binary64 spacing apart must not collapse. Names and
    # titles are inert data, including quotes, commas and HTML delimiters.
    title = "</script><b>&"
    csv = folder/"field.csv"
    csv.write_text(f'time,"v(a,b)",{title}[A]\n1,0,1\n1.0000000000000002,1,0\n')
    report = plot(csv, "--title", title)
    pair = report["groups"][0]
    assert unpack(pair["x"]) == [1, math.nextafter(1, 2)]
    assert [s["name"] for s in pair["traces"]] == ["v(a,b)", title]
    assert report["title"] == title
    for bad in ["1", "1,nan", "1,0\n0,1", "1,0\n1,2"]:
        csv.write_text(f"time,v(out)\n{bad}\n")
        run("plot", csv, "-o", folder/"invalid", code=2)
        assert not (folder/"invalid").exists()

    # Binary readers must also work in checkouts without NumPy or ngspice.
    header = b"{'descr': [('time', '>f8'), ('high[V]', '>f8'), ], 'fortran_order': False, 'shape': ( 2,), }   \n"
    npy = b"\x93NUMPY\x01\0" + struct.pack("<H", len(header)) + header + struct.pack(">4d", 0, 3, 1, 2)
    raw = (b"Title: Mirch transient\nDate: test\nPlotname: Transient Analysis\nFlags: real\n"
           b"No. Variables: 2\nNo. Points:  2\nVariables:\n\t0\ttime\ttime\n\t1\tv(x)\tvoltage\n"
           b"Binary:\n" + struct.pack("=4d", 0, 3, 1, 2))
    for name, content in [("case.npy", npy), ("case.raw", raw)]:
        src = folder/name
        src.write_bytes(content)
        group, = plot(src)["groups"]
        assert unpack(group["x"]) == [0, 1] and unpack(group["traces"][0]["y"]) == [3, 2]
        for broken in (content[:-1], content+b"x"):
            src.write_bytes(broken)
            run("plot", src, "-o", folder/"invalid", code=2)
            assert not (folder/"invalid").exists()

    ac = folder/"ac.jsonl"
    ac.write_text(run("step", ROOT/"tests/step/bandwidth.cir", "--json", "--ask",
                      "gain vdb(out)", "--ask", "angle vp(out)", code=1))
    bode = plot(ac)
    assert bode["axis"] == ["frequency", "Hz", True] and len(bode["groups"]) == 6
    assert len(bode["notes"]) == 2  # missed crossings at low gm
    g = bode["groups"][0]
    assert "gm=" in g["tag"] and "cc=" in g["tag"]
    gain, phase = g["traces"]
    assert (gain["unit"], phase["unit"]) == ("dB", "deg")
    for f, db, deg in zip(unpack(g["x"]), unpack(gain["y"]), unpack(phase["y"]), strict=True):
        w = 2*math.pi*f*1e-5
        assert abs(db-20*math.log10(20/math.hypot(1, w))) < 1e-10
        assert abs(deg+math.degrees(math.atan(w))) < 1e-10
    assert "different horizontal" in run("plot", ac, trace, "-o", folder/"mixed", code=2)

    # Select across sweeps in a single file. A linear group only conflicts
    # with the log axis if the user actually selected a curve from it.
    def divider(scale, name, voltage):
        return run("run", "-", "--json", stdin=f"""V1 in 0 ac {voltage}
R1 in out 1k
R2 out 0 1k
.ac {scale}
.measure {name} vm(out)
.end
""")

    linear = folder/"linear.json"
    linear.write_text(divider("lin 2 1 10", "other", 3))
    decade = folder/"decade.json"
    decade.write_text(divider("dec 1 1 10", "low", 1))
    for first, second in [(linear, decade), (decade, linear)]:
        assert "linear and logarithmic" in run("plot", first, second, code=2)
    sweeps = folder/"sweeps.jsonl"
    sweeps.write_text("\ufeff" + " \t\n"*4096 + linear.read_text() + decade.read_text()
                      + divider("oct 1 1 2", "high", 2))
    assert "linear and logarithmic" in run("plot", sweeps, code=2)
    selected = ("--only", "low", "--only", "high")
    report = plot(sweeps, *selected)
    assert report["axis"] == ["frequency", "Hz", True]
    low, high = report["groups"]
    for group, name, end, volts in [(low, "low", 10, .5), (high, "high", 2, 1)]:
        trace_data, = group["traces"]
        assert unpack(group["x"]) == [1, end] and trace_data["name"] == name
        assert unpack(trace_data["y"]) == [volts, volts]
    assert "missing signals high" in run("plot", sweeps, decade, *selected, code=2)
    unknown = json.loads(linear.read_text())
    unknown["sweep"]["scale"] = "invalid"
    linear.write_text(json.dumps(unknown))
    assert "unknown sweep scale" in run("plot", linear, code=2)

    dc = folder/"sweep.json"
    dc.write_text(run("run", "-", "--json", stdin="""V1 in 0 dc 0
V2 ref 0 dc 0
R1 in ref 10k
.dc V1 1 0 -0.25 V2 .25 .5 .25
.meas im i(V1)
.end
"""))
    curves = plot(dc)["groups"]
    assert len(curves) == 2
    for curve, ref in zip(curves, (.25, .5)):
        assert unpack(curve["x"]) == [0, .25, .5, .75, 1]
        assert str(ref) in curve["tag"]
        for drive, current in zip(unpack(curve["x"]), unpack(curve["traces"][0]["y"]), strict=True):
            assert abs(current-(ref-drive)*1e-4) < 1e-18

    family = folder/"family.jsonl"
    family.write_text(run("step", ROOT/"tests/step/divider.cir", "--json"))
    series = plot(family, "--axis", "temp")["groups"]
    assert len(series) == 2 and unpack(series[1]["x"]) == [-25, 25, 75]
    loads = plot(family, "--axis", "Rload", "-o", folder/"load.html")
    assert loads["axis"] == ["rload", "", False]
    assert unpack(loads["groups"][1]["x"]) == [1000, 10000]
    assert "missing .step axis" in run("plot", family, "--axis", "typo", code=2)
    duplicate = json.loads(family.read_text().splitlines()[0])
    duplicate["step"]["RLoad"] = 2000
    family.write_text(json.dumps(duplicate))
    assert "duplicate .step axis" in run("plot", family, "--axis", "rload", code=2)
    orbit = folder/"cycle.json"
    orbit.write_text(run("pss", ROOT/"examples/pss/pwm.cir", "--period", "2u",
                         "--probe", "out", "--wave", "--json"))
    assert abs(unpack(plot(orbit)["groups"][0]["x"])[-1] - 2e-6) < 1e-20
    failed = folder/"failed.json"
    failed.write_text('{"case":"cold","solve":"failed","error":"E_STEPS"}')
    assert "E_STEPS" in run("plot", failed, code=2)
    assert not Path(str(failed)+".html").exists()

    # A miss in a step response remains a hole. A second pass through
    # the same axis appears separately even if the repeated answer differs.
    def point(x, y):
        result = {"unit": "s", "status": "ok" if y is not None else "no_crossing_in_window"}
        if y is not None:
            result["value"] = y
        return json.dumps(dict(case=str(x), solve="ok", step={"drive": x},
                               status="ok" if y is not None else "incomplete",
                               results={"delay": result}))

    repeated = folder/"repeated.jsonl"
    repeated.write_text("\n".join([point(0, 1), point(1, None), point(2, 4), point(1, 8)]))
    data = plot(repeated)
    a, b = data["groups"]
    assert math.isnan(unpack(a["traces"][0]["y"])[1]) and unpack(b["traces"][0]["y"]) == [8]
    assert "repeat 2" in b["tag"] and "no_crossing" in data["notes"][0]
    assert "missing signals" in run("plot", repeated, "--only", "power", code=2)

    # One sample on either side of a discontinuity near a window edge.
    # Full windows start one UI apart. Unfolding must retain the tail.
    eye = folder/"pulse.csv"
    times = [0, .25, .5, math.nextafter(.5, 1), .625, .75, 1, 1.25, 1.5, 1.51]
    eye.write_text("time,v(d)\n" + "".join(f"{t},{int(t > .5)}\n" for t in times))
    report = plot(eye, "--eye", "250ms", "--origin", "500ms")
    assert report["eye"] == .25
    short = plot(eye, "--eye", "250m", "--origin", "500m", "-o", folder/"short.html")
    assert short["eye"] == report["eye"] and short["groups"] == report["groups"]
    assert "duration" in run("plot", eye, "--eye", "1nV", code=2)
    windows = report["groups"][0]["windows"]
    assert windows == [[.5, 2, 7], [.75, 5, 8], [1., 6, 9]]
    assert unpack(report["groups"][0]["x"]) == times
    assert "interval" in report["notes"][0]
    assert "complete unit intervals" in run("plot", eye, "--eye", "1s", code=2)
    assert "time trace" in run("plot", ac, "--eye", "1ns", code=2)
    assert "positive" in run("plot", eye, "--eye", "0ps", code=2)
    assert "4096" in run("plot", eye, "--eye", "1us", code=2)
