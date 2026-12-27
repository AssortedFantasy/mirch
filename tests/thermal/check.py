"""Verify shared junction heating by eliminating all electrical unknowns."""

import json
from math import exp, log1p, nextafter, pi
from pathlib import Path
import subprocess
import sys

MIRCH = Path(sys.argv[1]).resolve()
DECK = Path(__file__).resolve().parents[2] / "examples/physics/afterglow.cir"
PULSE = DECK.read_text()
K = 1.380649e-23 / 1.602176634e-19
AMBIENT = 300.15
SENSE = 10e-6


def run(deck, *args, code=0):
    p = subprocess.run([MIRCH, *args, "-"], input=deck, capture_output=True, text=True, timeout=15)
    assert p.returncode == code, (p.stderr, p.stdout[:400], deck)
    return json.loads(p.stdout)


def close(label, got, want, error):
    assert abs(got-want) <= error, (label, got, want, error)


def saturation(temp):
    return 1e-14*(temp/AMBIENT)**3 * exp(1.11/K * (1/AMBIENT-1/temp))


def volts(amps, rise):
    temp = AMBIENT+rise
    return K*temp*log1p(amps/saturation(temp))


def equilibrium(load, rload=40, rsense=20, rcase=100):
    # These low currents and thermal resistances give a contracting iteration.
    hot = cold = 0
    for _ in range(25):
        p = load*volts(load, hot)
        q = SENSE*volts(SENSE, cold)
        case = (p+q)*rcase
        hot, cold = case+p*rload, case+q*rsense
    return hot, cold, case


def hierarchy():
    # Forward references. Ypad inside each X names a local diode. The board
    # above both packages names instances, including a repeated child name.
    deck = """.model d d rth=20 cth=1u
Yboard Xp.Ypad Xs.Ypad rth=100 cth=20u
.subckt leg in params: sink=20
Ypad Dpart rth={sink}
Dpart in 0 d
.ends
Iload 0 load 250m
Xp load leg
Isense 0 sense 10u
Xs sense leg sink=10
.op
.measure board v(@Yboard[dt])
.measure load v(@Xp.Dpart[dt])
.measure difference v(@Xs.Dpart[dt],@Xp.Dpart[dt])
"""
    result = run(deck)["results"]
    hot, cold, case = equilibrium(.25, 40, 30)
    for key, expected in [("board", case), ("load", hot), ("difference", cold-hot)]:
        assert result[key]["unit"] == "K"
        close(key, result[key]["value"], expected, 1e-9)
    info = {d["name"]: d for d in run(deck, "--inspect")["devices"]}
    assert info["Yboard"]["pins"] == []
    assert info["Xs.Dpart"]["thermal_sink"] == "@Xs.Ypad[dt]"
    assert info["Xp.Ypad"]["thermal_sink"] == "@Yboard[dt]"
    assert info["Xs.Ypad"]["rth"] == 10
    bias = run(deck, "bias", "--json")
    assert set(bias["nodes"]) == {"0", "load", "sense"}
    parts = bias["devices"]
    assert parts["Yboard"]["terminals"] == {}
    for leg, amps in (("Xp", .25), ("Xs", SENSE)):
        d, y = parts[leg+".Dpart"], parts[leg+".Ypad"]
        close("current", d["terminals"]["p"]["i"], amps, 1e-12)
        close("diode power", d["heat"], amps*d["v"], 1e-12)
        close("case flow", y["heat"], d["heat"], 1e-12)
        close("parent", y["sink_rise"], case, 1e-9)
    close("board", parts["Yboard"]["heat"], case/100, 1e-12)
    g = run(deck, "sensitivity", "--json")["results"]["difference"]["derivatives"]
    def difference(r):
        h, c, _ = equilibrium(.25, rload=20+r, rsense=30)
        return c-h
    close("case slope", g["Xp.Ypad.rth"], (difference(20.01)-difference(19.99))/.02, 1e-8)


def transfer():
    # The only AC connection between the two electrical circuits is heat.
    # Eliminate each thermal branch to form a single equation for the case.
    head = PULSE.split(".tran")[0]
    ramp = next(line for line in head.splitlines() if line.startswith("Iload"))
    hot, cold, _ = equilibrium(.25)
    def slopes(i, rise):
        t = AMBIENT+rise
        a = i+saturation(t)
        return K*t/a, volts(i, rise)/t-(3*K+1.11/t)*i/a  # dV/di and dV/dT
    di, dh = slopes(.25, hot)
    _, dc = slopes(SENSE, cold)
    for freq in (1, 80, 10000):
        s = 2j*pi*freq
        gh, gc = 1/40, 1/20
        h = gh + s*50e-6 - .25*dh
        c = gc + s*100e-6 - SENSE*dc
        board = 1/100 + s*20e-6 + gh+gc - gh**2/h - gc**2/c
        expected = (volts(.25, hot)+.25*di) * gh/h / board * gc/c * dc
        drives = [(".25 ac .01", f".ac freq={freq}", "", .01, 5e-10)]
        if freq == 80:
            drives.append((f"tone(.25 1u {freq} 0)", f".hb freq={freq} harmonics=3 rtol=1e-7",
                           " k=1", 1e-6, 1e-8))
        for drive, analysis, harmonic, amplitude, limit in drives:
            deck = head.replace(ramp, "Iload 0 load "+drive)+analysis+"\n"
            for component in ("real", "imag"):
                deck += f".measure {component} v(sense) {component}{harmonic}\n"
            rows = run(deck)["results"]
            transfer = complex(rows["real"]["value"], rows["imag"]["value"])/amplitude
            close(analysis, transfer, expected, limit*abs(expected))


def pulse(cth, step_us, standby=1e-6):
    # Three thermal ODEs in seconds. Instantaneous electrical currents
    # are known over each ramp, so we invert the diode law exactly.
    def slope(i, state):
        h, s, c = state
        qh, qs = (h-c)/40, (s-c)/20
        return ((i*volts(i,h)-qh)/50e-6, (SENSE*volts(SENSE,s)-qs)/100e-6,
                (qh+qs-c/100)/cth)

    def add(x, k, dt):
        return tuple(a+dt*b for a, b in zip(x,k))

    state = equilibrium(standby)
    v = volts(SENSE,state[1])
    result = {"start": v, "minimum": v, "sensor_peak": state[1], "case_peak": state[2]}
    # Subdivide each 10 us edge separately. No step straddles a corner.
    for a,b,lo,hi in [(0,10,standby,.25), (10,5000,.25,.25),
                      (5000,5010,.25,standby), (5010,25000,standby,standby)]:
        n = (b-a)//step_us if lo==hi else 100//step_us
        dt = (b-a)*1e-6/n
        for j in range(n):
            m = lo+(hi-lo)*(j+.5)/n
            k = slope(lo+(hi-lo)*j/n, state)
            l = slope(m, add(state,k,dt/2))
            p = slope(m, add(state,l,dt/2))
            q = slope(lo+(hi-lo)*(j+1)/n, add(state,p,dt))
            state = add(state, (w+2*x+2*y+z for w,x,y,z in zip(k,l,p,q)), dt/6)
            last, v = v, volts(SENSE,state[1])
            if (last < .529) != (v < .529):
                key = "trip" if last > v else "release"
                assert key not in result
                result[key] = a*1e-6 + (j+(.529-last)/(v-last))*dt
            result["minimum"] = min(result["minimum"], v)
            result["sensor_peak"] = max(result["sensor_peak"], state[1])
            result["case_peak"] = max(result["case_peak"], state[2])
        if b == 5010:
            result["standby"] = v
            result["heater"] = state[0]
    return result


def delayed_trip():
    p = subprocess.run([MIRCH, "--stream", "--reuse"], capture_output=True, text=True, timeout=15,
                       input=f'one "{DECK}"\ntwo - Ycase.cth=100u\nundo -\n')
    assert p.returncode == 1, p.stderr
    one, two, undo = map(json.loads, p.stdout.splitlines())
    assert one["results"] == undo["results"]
    for row, cth in ((one, 20e-6), (two, 100e-6)):
        fine, coarse = pulse(cth,2), pulse(cth,5)
        assert fine.keys() == coarse.keys()
        assert row["solve"] == "ok"
        assert row["status"] == ("ok" if "trip" in fine else "incomplete")
        for key, entry in row["results"].items():
            if key not in fine:
                assert key in {"trip", "release"} and row is two
                assert entry["status"] == "no_crossing_in_window" and "value" not in entry
                continue
            tolerance = {"V": 5e-7, "K": 1e-4, "s": 1e-6}[entry["unit"]]
            close("reference "+key, coarse[key], fine[key], tolerance/10)
            close(key, entry["value"], fine[key], tolerance)
    assert one["results"]["trip"]["value"] > .00501
    samples = "\n".join(line for line in PULSE.splitlines() if not line.endswith((" min", " max")))
    slopes = run(samples, "sensitivity", "--json")["results"]
    a, b = pulse(19.9e-6,2), pulse(20.1e-6,2)
    # An event slope is the slope of an interpolated crossing on the
    # accepted grid. Allow 1% for the two local crossing segments.
    for key in ("standby", "trip", "release"):
        want = (b[key]-a[key])/2e-7
        factor = 1e-4 if key == "standby" else .01
        close(key+" slope", slopes[key]["derivatives"]["Ycase.cth"], want, factor*abs(want))


def turn_off():
    # One binary64 timestamp before turn-off the drive is still 21.68 fA.
    # The voltage can change by millivolts before the next representable
    # sample. Use a temperature obtained by integrating heat alone.
    stop = .00501
    before = nextafter(stop,0)
    amps = .25*(stop-before)/(stop-.005)
    ramp = "pwl(0 0 10u 250m 5m 250m 5.01m 0)"
    zero = PULSE.replace("{idle}","0")
    assert ramp in zero
    reference = pulse(20e-6,2,0)
    points = f""".measure before v(load) at={before}
.measure off v(load) at=5.01m
.measure tiny v(load) fall=1 level=1m
.measure edge v(load) fall=1 level=1m from=5.01m
"""
    for drive in (ramp, "pulse(0 250m 0 10u 10u 4.99m 25m)"):
        circuit = zero.replace(ramp,drive).replace(".end",points)
        row = run(circuit, code=1)
        assert row["solve"] == "ok" and row["status"] == "incomplete"
        rows = row["results"]
        close("last driven point", rows["before"]["value"], volts(amps,reference["heater"]), 1e-7)
        close("heater off", rows["off"]["value"], 0, 1e-9)
        assert rows["tiny"]["status"] == "uncertain_crossing" and "value" not in rows["tiny"]
        assert rows["edge"]["status"] == "uncertain_crossing" and "value" not in rows["edge"]
        for key in ("trip","release","standby","minimum","case_peak","sensor_peak"):
            close(key, rows[key]["value"], reference[key], 1e-4 if key.endswith("peak") else 1e-6)
    simple = f"""I1 0 load {ramp}
D1 load 0 d
.model d d
.tran to=5.1m maxstep=50u rtol=1e-5 atol=1e-8
"""
    plain = run(simple+points, code=1)["results"]
    close("ambient inversion", plain["before"]["value"], volts(amps,0), 1e-9)
    # Start an edge late enough to encounter the same limit going up.
    up = nextafter(.005,1.)
    delayed = simple.replace(ramp,"pwl(0 0 5m 0 5.01m 250m)")
    rise = run(delayed+f".measure up v(load) at={up}\n.measure edge v(load) rise=1 level=1m\n",
               code=1)["results"]
    close("rise inversion", rise["up"]["value"], volts(amps,0), 1e-9)
    assert rise["edge"]["status"] == "uncertain_crossing"
    # A real capacitance holds the drop up when the source switches off.
    stored = run(simple.replace("d d","d d rth=40 cth=50u cj0=10p")+points, code=1)["results"]
    assert stored["tiny"]["status"] == "no_crossing_in_window" and stored["off"]["value"] > .5
    # Never silently integrate the unresolved voltage chord.
    integral = run(simple+".measure area v(load) integral\n", code=1)
    assert integral["error"]["code"] == "E_TIME_RESOLUTION", integral
    after = run(simple+".measure area v(load) integral from=5.01m\n")
    close("after turn-off", after["results"]["area"]["value"], 0, 1e-14)


def invalid():
    base = "I1 0 hot 1m\nD1 hot 0 d\n.model d d rth=20\n.op\n"
    for line, code in [
        ("Ycase I1 rth=5", "E_THERMAL"),
        ("Ycase missing rth=5", "E_THERMAL"),
        ("Ycase rth=5", "E_THERMAL"),
        ("Ycase D1 D1 rth=5", "E_THERMAL"),
        ("Ya D1 rth=5\nYb d1 rth=6", "E_THERMAL"),
        ("Ya Yb rth=5\nYb Ya D1 rth=5", "E_THERMAL"),
        ("Ya D1 Ya rth=5", "E_THERMAL"),
        ("Ya D1 rth=0", "E_RANGE"),
        ("Ya D1 rth=5 cth=-1", "E_RANGE"),
        ("Ya D1 rth=5\n.measure bad v(@Ya[dt],hot)", "E_PROBE"),
        ("Ya D1 rth=5\nR1 @Ya[dt] 0 1", "E_DUPLICATE"),
    ]:
        row = run(base+line+"\n", code=1)
        assert row["error"]["code"] == code and row["solve"] == "not_run", row
    # A thermal path must never supply an electrical DC return.
    row = run(base.replace("D1 hot 0", "D1 hot floating")+"Ya D1 rth=5\n", code=1)
    assert row["error"]["code"] == "E_SINGULAR", row


def inspect():
    def describe(name):
        return subprocess.check_output([MIRCH, "inspect", DECK, name], text=True, timeout=10)
    case = describe("@Ycase[dt]")
    assert "Dload" in case and "Dsense" in case and "100 K/W" in case and "20 uJ/K" in case, case
    assert "@Ycase[dt]" in describe("@Dsense[dt]")
    assert "Ycase" not in describe("0")


def units():
    # Spelling alone does not make a private node. Query the electrical
    # lookalike first to make sure a batch indexes both kinds correctly.
    deck = """V1 @N[dt] 0 1
R1 @N[dt] 0 10k rth=1k
Ycase R1 rth=200
.op
.measure a v(@N[dt])
.measure b v(@R1[dt],@Ycase[dt])
"""
    rows = run(deck)["results"]
    assert rows["a"]["unit"] == "V" and rows["b"]["unit"] == "K"
    close("voltage", rows["a"]["value"], 1, 1e-12)
    close("temperature", rows["b"]["value"], .1, 1e-12)


def nearly_isothermal():
    # Independently heated 20 K case. Rounding two rises before subtraction
    # loses even a resolvable 1 pW at a good thermal contact.
    base = """V1 in 0 1
Rhot in 0 1 rth=1
"""
    for r in (1e3, 1e12):
        deck = base+f"""Rquiet in 0 {r} rth=.01
Ycase Rhot Rquiet rth=20
.op
.measure diff v(@Rquiet[dt],@Ycase[dt])
"""
        row = run(deck)
        close("contact rise", row["results"]["diff"]["value"], .01/r, 1e-17)
        bias = run(deck, "bias", "--json")["devices"]["Rquiet"]
        close("quiet power", bias["heat"], 1/r, 1e-15)
    # The two drops must use the same heat. The diode law and stored
    # energy must still see the full junction temperature above ambient.
    deck = base+"""Iq 0 q 10u
Dquiet q 0 d
.model d d rth=.01 cth=1m cj0=20p
Ypad Dquiet rth=.02 cth=10
Ycase Rhot Ypad rth=20
.op
.measure v v(q)
.measure junction v(@Dquiet[dt],@Ypad[dt])
.measure pad v(@Ypad[dt],@Ycase[dt])
"""
    rows = run(deck)["results"]
    rise = 20.
    for _ in range(8):
        p = SENSE*volts(SENSE,rise)
        rise = 20+20.03*p
    close("forward voltage", rows["v"]["value"], volts(SENSE,rise), 1e-10)
    close("junction rise", rows["junction"]["value"], .01*p, 1e-17)
    close("pad rise", rows["pad"]["value"], .02*p, 2e-17)
    bias = run(deck, "bias", "--json")["devices"]
    for device in ("Dquiet", "Ypad"):
        close("power", bias[device]["heat"], p, 1e-15)
    close("charge", bias["Dquiet"]["terminals"]["p"]["q"], 20e-12*volts(SENSE,rise), 1e-20)


if __name__ == "__main__":
    hierarchy()
    transfer()
    delayed_trip()
    turn_off()
    invalid()
    inspect()
    units()
    nearly_isothermal()
