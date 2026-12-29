"""Validate Mirch BSIM4 DC, AC and transient analyses against ngspice 47."""

import argparse
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


DECK = Path(__file__).with_name("inverter.cir").resolve()
# 0.25 ps per crossing, 0.025 fC supply charge and 1 mV per extremum.
LIMITS = dict(fall_time=2.5e-13, rise_time=2.5e-13, charge=2.5e-17,
              peak=1e-3, trough=1e-3)


def run(directory, cmd):
    result = subprocess.run(cmd, capture_output=True, cwd=directory, timeout=30,
                            text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    if result.returncode:
        raise ValueError(f"{cmd} status {result.returncode}\n{result.stdout}{result.stderr}")
    return result.stdout


def ngspice(directory, engine, width, step):
    deck = DECK.read_text().partition(".tran")[0]
    deck = deck.replace("level=54", "level=54 version=4.8.3").replace("w=2u", f"w={width}")
    deck += f""".option method=gear maxord=2 reltol=1e-7 abstol=1e-15 vntol=1e-9 chgtol=1e-22
.tran {step} 3n 0 {step}
.control
set numdgt=17
set wr_singlescale
set wr_vecnames
run
wrdata samples.dat v(out) i(vdd)
.endc
.end
"""
    (directory / "test.cir").write_text(deck)
    # Keep every accepted point. In ngspice 47 the .measure transcript
    # rounds these quantities to six significant digits even with numdgt=17.
    samples = directory / "samples.dat"
    samples.unlink(missing_ok=True)
    run(directory, [engine, "-n", "-b", "test.cir"])
    lines = samples.read_text().splitlines()
    if not lines or lines[0].split() != ["time", "v(out)", "i(vdd)"]:
        raise ValueError("missing or malformed ngspice samples")
    rows = [tuple(map(float, line.split())) for line in lines[1:]]
    if (not rows or rows[0][0] != 0 or not math.isclose(rows[-1][0], 3e-9) or
            not all(math.isfinite(x) for row in rows for x in row)):
        raise ValueError("truncated or nonfinite ngspice samples")
    edges, area = [], []
    for (t0, v0, i0), (t, v, i) in pairwise(rows):
        if t <= t0:
            raise ValueError("out-of-order ngspice samples")
        if v0 > 0.6 >= v or v0 < 0.6 <= v:
            edges.append(t0 + (t-t0)*(0.6-v0)/(v-v0))
        area.append((t-t0)*(i0+i)/2)
    if len(edges) != 2 or rows[0][1] <= 0.6:
        raise ValueError(f"expected falling then rising edge, got {edges}")
    return dict(fall_time=edges[0], rise_time=edges[1], charge=math.fsum(area),
                peak=max(row[1] for row in rows), trough=min(row[1] for row in rows))


def mirch(directory, engine, width, refine):
    deck = DECK
    if refine:
        deck = directory / "refined.cir"
        settings = "maxstep=1p rtol=1e-5 atol=1e-8"
        if settings not in DECK.read_text():
            raise ValueError("update the refinement settings for the new deck")
        deck.write_text(DECK.read_text().replace(settings, "maxstep=0.5p rtol=2e-6 atol=2e-9"))
    data = json.loads(run(directory, [engine, deck, f"Mp.w={width}"]))
    if data["status"] != "ok":
        raise ValueError(f"Mirch solve failed {data}")
    return {k: data["results"][k]["value"] for k in LIMITS}


def compare(label, values, reference, fraction, limits=LIMITS):
    for key, limit in limits.items():
        delta = abs(values[key] - reference[key])
        if not math.isfinite(delta) or delta > fraction*limit:
            raise ValueError(f"{label} {key} got {values[key]:.17g}, "
                             f"expected {reference[key]:.17g} ± {fraction*limit:g}")


def short_ramps(directory, engine, ng_engine):
    # From a DC equilibrium, a unit ramp excites the high-frequency
    # capacitive part of the admittance at t=0+. Contact resistances
    # make the internal voltages dynamic. The oracle uses a different
    # circuit analysis, but shares the device equations with Mirch.
    dut = """Vd drain 0 .8
M1 drain gate 0 0 nb w=1.1u l=180n nrs=1 nrd=1
.model nb nmos (level=54 version=4.8.3 vth0=.32 u0=.05 rsh=10)
"""
    path = directory / "ramp.cir"
    path.write_text("Short ramp reference\n" + dut + """Vg gate 0 -.0002 ac 1
.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
set numdgt=17
ac lin 1 1e18 1e18
print i(vg)
ac lin 1 1e19 1e19
print i(vg)
.endc
.end
""")
    output = run(directory, [ng_engine, "-n", "-b", path])
    values = re.findall(r"^i\(vg\) = (\S+)$", output, re.M)
    if len(values) != 2:
        raise ValueError(f"missing ngspice ramp admittance\n{output}")
    caps = [-float(v.split(",")[1])/(2*math.pi*f)
            for v, f in zip(values, (1e18, 1e19))]
    if not (caps[1] > 0 and math.isclose(*caps, rel_tol=1e-8)):
        raise ValueError(f"unresolved ramp capacitance {caps}")
    start = 125e-12
    expected = -caps[1] * (.2002 / 15e-12)

    def endpoint(pulse, sample, stop=None):
        path.write_text(dut + f"""Vg gate 0 pulse({pulse} 15p 15p 600p 2n)
.tran to={sample if stop is None else stop} maxstep=2p rtol=1e-5 atol=1e-8
.measure gate i(Vg) at={sample}
""")
        return json.loads(run(directory, [engine, "--generic", path]))["results"]["gate"]["value"]

    for ticks in (1, 4096, 65536):
        for stop in (None, 150e-12):
            measured = endpoint("-.0002 .2 125p", start + ticks*math.ulp(start), stop)
            if not math.isclose(measured, expected, abs_tol=5e-12):
                raise ValueError(f"ramp +{ticks} ticks {measured} A, expected {expected} A")

    # With no intermediate probe, drawing a line from the old current
    # through the first step made a crossing appear after the actual jump.
    path.write_text(dut + """Vg gate 0 pulse(-.0002 .2 125p 15p 15p 600p 2n)
.tran to=150p maxstep=2p rtol=1e-5 atol=1e-8
.measure late i(Vg) fall=1 level=-10u from=125.000001p
""")
    p = subprocess.run([engine, "--generic", path], capture_output=True, text=True, timeout=10)
    report = json.loads(p.stdout)
    if (p.returncode != 1 or report["solve"] != "ok" or
            report["results"]["late"]["status"] != "uncertain_crossing"):
        raise ValueError(f"expected an unresolved current crossing, got {report}")

    # Stop a falling ramp. Its contacts have not yet relaxed to the DC
    # bias. Compare the current jump to the nearby static limit at 0.1%.
    # Probe both the very next tick and the gap at which a former solve
    # could return a plausible current that was 6.6% too high.
    fall = ".2 -.0002 110p"
    before = endpoint(fall, math.nextafter(start, 0))
    for stop in (start, 1.250000000001e-10):
        jump = endpoint(fall, stop) - before
        if not math.isclose(jump, expected, rel_tol=1e-3):
            raise ValueError(f"ramp jump at {stop} s {jump} A, expected near {expected} A")


def recharge(directory, engine):
    # Off-state SRAM access device. ngspice Gear, 5 fs maximum step,
    # reltol=1e-7, abstol=1e-15, vntol=1e-9, chgtol=1e-22.
    for method in ("bdf", "trap", "sdirk2"):
        cmd = [engine, DECK.with_name("recharge.cir"), f"tran.method={method}"]
        result = json.loads(run(directory, cmd))["results"]
        compare(f"bitline recharge {method}", {k: r["value"] for k, r in result.items()},
                dict(supply=-7.52237e-15, final=1.1), 1, dict(supply=1e-18, final=1e-6))


def reversals(directory, engine, ng_engine):
    """Right derivative at Vds=0 on the reversed branch, with no series contacts."""
    path = directory / "reversal.cir"
    for version in ("4.5", "4.6.5", "4.7", "4.8.3"):
        for kind, sign in (("n", 1), ("p", -1)):
            dut = f"""M1 d g 0 0 nb w=1.1u l=180n
.model nb {kind}mos (level=54 version={version} vth0={sign*.32} u0=.05)
Vg g 0 {sign}
"""
            # All pins are clamped. At any frequency the imaginary
            # part of the AC admittance is omega times capacitance.
            path.write_text("Reversed terminal admittance\n" + dut + f"""Vd d 0 {-sign*1e-10} ac 1
.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
set numdgt=17
ac lin 1 1e9 1e9
print i(vg) i(vd)
.endc
.end
""")
            text = run(directory, [ng_engine, "-n", "-b", path])
            currents = {name: -sign*1e10*float(v.split(",")[1])/(2*math.pi*1e9)
                        for name, v in re.findall(r"^i\(v([gd])\) = (\S+)$", text, re.M)}
            if set(currents) != {"g", "d"}:
                raise ValueError(f"missing reversed admittance\n{text}")
            for count in (1, 16, 4096):
                stop = 125e-12 + count*math.ulp(125e-12)
                path.write_text(dut + f"""Vd d 0 pulse(0 {-sign*.1} 125p 10p 10p 600p 2n)
.tran to={stop} maxstep=2p rtol=1e-5 atol=1e-8
.measure g i(Vg) at={stop}
.measure d i(Vd) at={stop}
""")
                result = json.loads(run(directory, [engine, "--generic", path]))["results"]
                compare(f"{kind}mos {version} reversal +{count} ticks",
                        {k: result[k]["value"] for k in currents}, currents, 1,
                        dict(g=1e-12, d=1e-12))


def mirror(directory, mirch_engine, ng_engine, report):
    deck = DECK.with_name("mirror.cir")
    text = deck.read_text().partition(".op")[0]
    ac = directory / "ac.cir"
    ac.write_text(text + """.ac freq=1Meg
.measure real i(Vout) real
.measure imag i(Vout) imag
.end
""")
    other = directory / "ng.cir"
    other.write_text("BSIM4 mirror\n" + text.replace("level=54", "level=54 version=4.8.3")
                     + """.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
set numdgt=17
op
print v(ref) i(vout)
ac lin 1 1Meg 1Meg
print i(vout)
.endc
.end
""")
    output = run(directory, [ng_engine, "-n", "-b", other])
    values = re.findall(r"^(?:v\(ref\)|i\(vout\)) = (\S+)$", output, re.M)
    if len(values) != 3:
        raise ValueError(f"missing ngspice mirror results\n{output}")
    reference = [float(values[0]), float(values[1]), *map(float, values[2].split(","))]
    dc_results = json.loads(run(directory, [mirch_engine, deck]))["results"]
    ac_results = json.loads(run(directory, [mirch_engine, ac]))["results"]
    bias = dc_results["bias"]["value"]
    results = [bias, dc_results["drain"]["value"],
               ac_results["real"]["value"], ac_results["imag"]["value"]]
    if report:
        print(json.dumps(dict(mirror=results, ngspice=reference)))
    keys = ("bias", "drain", "real", "imag")
    compare("mirror DC and AC", dict(zip(keys, results)), dict(zip(keys, reference)), 1,
            limits=dict(bias=1e-9, drain=1e-12, real=1e-12, imag=1e-14))

    # With equal drain bias the two devices must draw the same current.
    # Compare the low-frequency output admittance to a DC finite difference.
    def current(voltage):
        data = json.loads(run(directory, [mirch_engine, deck, f"Vout.dc={voltage}"]))
        return data["results"]["drain"]["value"]

    if abs(current(bias) + 1e-4) > 1e-12:
        raise ValueError(f"mirror mismatch at equal drain bias {bias}")
    h = 1e-5
    slope = (current(0.8+h)-current(0.8-h))/(2*h)
    if not math.isclose(slope, results[2], rel_tol=1e-6):
        raise ValueError(f"mirror DC slope {slope} vs AC real {results[2]}")


def terminals(directory, mirch_engine, ng_engine):
    """Compare every external branch after solving hidden contact, gate and body nodes."""
    for version in ("4.5", "4.6.5", "4.7.0", "4.8.3"):
        for p, kind in enumerate(("n", "p")):
            for reverse in (False, True):
                voltages = [0.1, 1., 0.8, -0.05] if reverse else [0.8, 1., 0.1, -0.05]
                if p:
                    voltages = [1.2-v for v in voltages]
                for drive in "dgsb":
                    lines = [
                        f".temp {125 if p else 25}",
                        "M1 d g s b test w=2u l=180n nf=2 m=2.5 ad=1e-13 as=2e-13 "
                        "pd=2.4u ps=2.8u nrd=2 nrs=1",
                        f".model test {kind}mos (level=54 version={version} rgatemod=3 rbodymod=1 "
                        f"rdsmod={int(reverse)} rsh=17 rshg=8 tnom=30 vth0={'-' if p else ''}0.44 u0=0.06)",
                    ]
                    lines += [f"V{k} {k} 0 {x} ac {int(k == drive)}"
                              for k, x in zip("dgsb", voltages)]
                    probes = "print " + " ".join(f"i(v{k})" for k in "dgsb")
                    ng = directory / "ng.cir"
                    ng.write_text("\n".join(["BSIM4 internal voltages", *lines,
                        ".option reltol=1e-10 abstol=1e-15 vntol=1e-10",
                        ".control", "set numdgt=17", "op", probes,
                        "ac lin 1 1G 1G", probes, ".endc", ".end", ""]))
                    output = run(directory, [ng_engine, "-n", "-b", ng])
                    ref = re.findall(r"^i\(v([dgsb])\) = (\S+)$", output, re.M)
                    if "".join(k for k, _ in ref) != "dgsb" * 2:
                        raise ValueError(f"missing ngspice currents\n{output}")
                    for ac in [False, True]:
                        if not ac and drive != "d":
                            continue
                        quantities = ["real", "imag"] if ac else [""]
                        measures = [f".measure {mode}{k} i(V{k}) {mode}"
                                    for k in "dgsb" for mode in quantities]
                        deck = directory / "private.cir"
                        deck.write_text("\n".join([*lines, ".ac freq=1G" if ac else ".op",
                                                   *measures, ".end", ""]))
                        data = json.loads(run(directory, [mirch_engine, deck]))
                        if data["stats"]["unknowns"] != 15:
                            raise ValueError(f"expected 7 internal voltage nodes, got {data}")
                        for key, value in ref[4*ac:4*ac+4]:
                            for mode, expected in zip(quantities, map(float, value.split(",")), strict=True):
                                got = data["results"][mode+key]["value"]
                                if not math.isclose(got, expected, rel_tol=1e-7, abs_tol=5e-13):
                                    raise ValueError(f"{deck.read_text()}\ndrive {drive} {mode}({key}) "
                                                     f"got {got:.17g}, expected {expected:.17g}")


def contacts(directory, engine):
    """A 10 mΩ drain contact can require more than binary64 node precision."""
    path = directory / "contact.cir"
    for version in ("4.5", "4.6.5", "4.7.0", "4.8.3"):
        for sign, kind in ((1,"n"), (-1,"p")):
            # Center the first solve at the drain. Shift every bias exactly
            # for the repeat. The 11.375 V drain then has 178 fA grid spacing.
            def bias(shift):
                sources = "".join(f"V{k} {k} 0 {sign*(v+shift)}\n"
                                  for k,v in zip("dgsb", (1.375, 1.5, 0, -0.125)))
                path.write_text(f".model t {kind}mos (level=54 version={version} "
                                f"rsh=1 u0=.05 vth0={.45*sign})\n"
                                "M1 d g s b t w=2u l=600n nrd=.01 nrs=0\n" +
                                sources + ".op\n" +
                                "".join(f".measure {k} i(V{k})\n" for k in "dgsb") + ".end\n")
                data = json.loads(run(directory, [engine, path]))
                currents = {k: r["value"] for k,r in data["results"].items()}
                if not (3e-4 < -sign*currents["d"] < 4e-4 and
                        abs(math.fsum(currents.values())) < 1e-15):
                    raise ValueError(f"contact imbalance {path.read_text()} {data}")
                return currents
            baseline = bias(-1.375)
            shifted = bias(10)
            limits = dict.fromkeys("dgsb", 1e-15)
            compare(f"contact {version} {kind}", shifted, baseline, 1, limits)
            # The bias command re-evaluates the isolated device, with
            # independent rows for each pin. It needs the extra bits too.
            view = json.loads(run(directory, [engine, "bias", path, "--json"]))
            pins = view["devices"]["M1"]["terminals"]
            compare(f"contact readout {version} {kind}",
                    {k: -p["i"] for k,p in pins.items()}, shifted, 1, limits)


def quiet_cycle(directory, engine):
    """Closed, leakage-free gate excursion with 4 µV per step at the cap."""
    deck = directory / "quiet.cir"
    deck.write_text("""Vd d 0 .8
Vg g 0 pulse(.6 .6004 10p 100p 100p 20p 1n)
.model n nmos (level=54 version=4.8.3 vth0=0.45 u0=0.05 igcmod=0 igbmod=0)
M1 d g 0 0 n w=1u l=180n
.tran to=250p maxstep=1p rtol=1e-5 atol=1e-6
.measure gate i(Vg) integral
.measure up i(Vg) integral from=0 to=120p
.measure down i(Vg) integral from=120p to=250p
.measure start i(Vd) at=0
.measure top i(Vd) at=120p
.measure finish i(Vd) at=250p
.end
""")
    for args in (["--profile", deck], [deck, "tran.method=bdf"]):
        result = json.loads(run(directory, [engine, "--generic", *args]))
        if result["status"] != "ok":
            raise ValueError(f"gate excursion failed {result}")
        if "--profile" in args and not result["stats"]["profile"].get("bsim_predictions"):
            raise ValueError("gate excursion never exercised the BSIM4 predictor")
        q = {name: data["value"] for name, data in result["results"].items()}
        # Terminal charge is a state function. The gate must deliver a
        # nonzero charge then recover it, and the drain must return to DC.
        budget = 5e-5 * abs(q["up"])
        if not (q["up"] < -1e-19 and abs(q["down"] + q["up"]) < budget
                and abs(q["gate"]) < budget and q["top"] < q["start"] - 1e-9
                and abs(q["finish"] - q["start"]) < 1e-15):
            raise ValueError(f"gate excursion {args}: {q}")


def gate_cycle(directory, mirch_engine, ng_engine):
    """Check driven and returned gate charge through all seven private nodes."""
    original = DECK.with_name("gate.cir").read_text()
    card = directory / "gate.cir"
    for version in ("4.5", "4.6.5", "4.7.0", "4.8.3"):
        text = original.replace("version=4.5", f"version={version}")
        card.write_text(text)
        view = json.loads(run(directory, [mirch_engine, "--inspect", card]))
        model = view["compact_models"]["test"]
        device = next(d for d in view["devices"] if d["name"] == "M1")
        linked = "4.5.0" if version == "4.5" else version
        if (model["version"] != linked or model["level"] != 54 or model["parameters"]["tnom"] != 30
                or len(set(device["internal_nodes"])) != 7 or device["parameters"]["nf"] != 2):
            raise ValueError(f"version={version} incomplete inspection {view}")
        data = json.loads(run(directory, [mirch_engine, card]))
        observed = {k: v["value"] for k, v in data["results"].items()}
        if abs(observed["closed"]) > 2e-19:
            raise ValueError(f"version={version} nonzero gate loop charge {observed}")
        if abs(math.fsum(observed[k] for k in ("d", "closed", "s", "b"))) > 1e-20:
            raise ValueError(f"version={version} integrated terminal imbalance {observed}")

        def reference(step):
            deck = "BSIM4 gate cycle\n" + text.partition(".tran")[0] + f"""
.option method=gear maxord=2 reltol=1e-7 abstol=1e-15 vntol=1e-9 chgtol=1e-22
.tran {step} 1n 0 {step}
.control
set numdgt=17
set wr_singlescale
set wr_vecnames
run
wrdata gate.dat i(vd) i(vg) i(vs) i(vb)
.endc
.end
"""
            ng = directory / "ng.cir"
            ng.write_text(deck)
            samples = directory / "gate.dat"
            samples.unlink(missing_ok=True)
            run(directory, [ng_engine, "-n", "-b", ng])
            lines = samples.read_text().splitlines()
            if not lines or lines[0].split() != ["time", "i(vd)", "i(vg)", "i(vs)", "i(vb)"]:
                raise ValueError(f"version={version} missing gate samples")
            rows = [list(map(float, line.split())) for line in lines[1:]]
            if (not rows or rows[0][0] != 0 or not math.isclose(rows[-1][0], 1e-9)
                    or any(len(row) != 5 or not all(map(math.isfinite, row)) for row in rows)
                    or any(a[0] >= b[0] for a, b in pairwise(rows))):
                raise ValueError(f"version={version} invalid gate samples")

            def integral(column, stop=1e-9):
                parts = []
                for a, b in pairwise(rows):
                    if a[0] >= stop:
                        break
                    h = min(stop, b[0]) - a[0]
                    slope = (b[column] - a[column]) / (b[0] - a[0])
                    parts.append(h * (a[column] + 0.5*h*slope))
                return math.fsum(parts)

            return dict(gate=integral(2, 5e-10), closed=integral(2),
                        d=integral(1), s=integral(3), b=integral(4))

        rough, fine = reference("0.5p"), reference("0.125p")
        limits = dict(gate=2e-19, closed=2e-19, d=1e-18, s=1e-18, b=2e-19)
        compare(f"gate reference refinement {version}", rough, fine, 0.5, limits)
        compare(f"gate cycle {version}", observed, fine, 1, limits)


def layout_changes(directory, engine):
    """Compare each reusable setup and topology with a separate fresh solve."""
    path = directory / "layout.cir"
    path.write_text(""".param tempc=25 mobility=0.06 width=2u
.temp {tempc}
Vd d 0 0.8
Vg g 0 1.0
M1 d g 0 0 n w={width} l=180n nf=2 m=2 ad=1e-13 as=2e-13 nrd=1 nrs=1 rgatemod=0 rbodymod=0 sa=300n sb=300n sd=300n sc=300n ngcon=1
.model n.1 nmos (level=54 version=4.7.0 wmin=1u wmax=2u lmin=100n lmax=1u u0={mobility})
.model n.2 nmos (level=54 version=4.5 wmin=2u wmax=4u lmin=100n lmax=1u tnom=30 vth0=0.44 u0={mobility} rsh=17 rshg=8 kvth0=1e-8)
.op
.measure drain i(Vd)
.end
""")
    edits = [("", 6), ("Vg.dc=1.2", 6), ("Vd.dc=0.6", 6),
             ("width=1.5u", 4), ("Vg.dc=0.9", 6), ("", 6),
             ("M1.rbodymod=1 M1.rgatemod=3", 11),
             ("M1.nrd=0 M1.nrs=0 M1.m=1", 4), ("", 6),
             ("tempc=85", 6), ("M1.w=1.5u", 4), ("mobility=0.05", 6),
             ("mobility=0.05 Vg.dc=1.1", 6), ("M1.nrd=-1", None),
             ("", 6), ("width=1.5u M1.w=2u", 6), ("", 6)]
    # Negative distances formerly suppressed stress just like an explicit
    # zero. Interleave invalid edits with valid resets of the same field.
    for key in ("sa", "sb", "sd", "sc"):
        edits += [(f"M1.{key}=-1n", None), (f"M1.{key}=0", 6), ("", 6)]
    edits += [("M1.ngcon=1.5", None), ("M1.ngcon=2", 6)]
    # Exceed the context limit then return to previously used settings.
    edits += [(f"tempc={temp}", 6) for temp in range(40)] + edits[:4]
    requests = "".join(f"{i} {'layout.cir' if i == 0 else '-'} {edit}\n"
                       for i, (edit, _) in enumerate(edits))
    p = subprocess.run([engine, "--batch", "--reuse"], input=requests, cwd=directory,
                       capture_output=True, text=True, timeout=10)
    if not p.returncode:
        raise ValueError("missing invalid instance diagnostic")
    baseline = None
    for i, (row, (edit, size)) in enumerate(zip(p.stdout.splitlines(), edits, strict=True)):
        reused = json.loads(row)
        if i in (1, 2, 3):
            want = "patch" if i < 3 else "rebind"
            if reused["stats"]["elaboration"] != want:
                raise ValueError(f"expected {want} for {edit} after repeated source edits")
        if size is None:
            if (reused.get("status") != "invalid" or reused["solve"] != "not_run"
                    or reused["error"]["code"] != "E_MODEL"):
                raise ValueError(f"bad diagnostic for {edit} {reused}")
            continue
        fresh = json.loads(run(directory, [engine, path, *edit.split()]))
        if i == 0:
            baseline = fresh["results"]
        if edit in ("M1.sa=0", "M1.sb=0", "M1.sd=0") and fresh["results"] == baseline:
            raise ValueError(f"fixture should change drain current when {edit} disables stress")
        if reused["stats"]["unknowns"] != size or reused["results"] != fresh["results"]:
            raise ValueError(f"layout change {edit} gave {reused}, expected {fresh}")


def reject_unsupported(directory, engine):
    deck = directory / "bad.cir"
    for model, instance in [
        ("version=4.9", ""), ("trnqsmod=1", ""), ("acnqsmod=1", ""),
        ("rgatemod=4", ""), ("rbodymod=1.5", ""), ("vtho=0.4 vth0=0.5", ""),
        ("xpart=-1", ""), ("", "dtemp=30"), ("", "icvds=0.1"),
        ("version=4.5", "trnqsmod=1"), ("", "off=1"), ("", "nf=1.5"),
        ("ngcon=3", ""), ("", "sca=-1"), ("", "scb=-1"), ("", "scc=-1")
    ]:
        deck.write_text(f"Vd d 0 1\nM1 d d 0 0 n {instance}\n"
                        f".model n nmos (level=54 {model})\n.op\n.measure i i(Vd)\n.end\n")
        p = subprocess.run([engine, deck], capture_output=True, text=True, timeout=10)
        result = json.loads(p.stdout)
        if not p.returncode or result.get("solve") != "not_run" or result["error"]["code"] != "E_MODEL":
            raise ValueError(f"expected E_MODEL for {deck.read_text()} got {p.stdout} {p.stderr}")


def body_fold(directory, engine):
    deck = DECK.with_name("body-fold.cir")
    for method in ("bdf", "trap", "sdirk2"):
        cmd = [engine, "run", deck, "--json", f"tran.method={method}"]
        p = subprocess.run(cmd, cwd=directory, capture_output=True, text=True, timeout=10)
        row = json.loads(p.stdout)
        err = row.get("error", {})
        slope = re.search(r"@M1\[body\].*dQ/dV=(\S+) F", err.get("message", ""))
        if (not p.returncode or row["solve"] != "failed" or err.get("code") != "E_NEWTON"
                or not slope or not -8e-16 < float(slope[1]) < -7e-16):
            raise ValueError(f"unexpected forward body diagnostic for {cmd}: {row}")
        # Lower both diffusion voltages by 480 mV at the same Vds.
        control = json.loads(run(directory, cmd + ["Vd.dc=3.46", "Vs.dc=3.70"]))
        if not -8e-17 < control["results"]["qg"]["value"] < -7e-17:
            raise ValueError(f"unexpected gate charge for {cmd}: {control}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("ngspice", type=Path)
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--reference-step", default="0.125p", choices=["0.125p", "0.25p"])
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        directory = Path(temp)
        reject_unsupported(directory, args.mirch.resolve())
        layout_changes(directory, args.mirch.resolve())
        contacts(directory, args.mirch.resolve())
        body_fold(directory, args.mirch.resolve())
        recharge(directory, args.mirch.resolve())
        short_ramps(directory, args.mirch.resolve(), args.ngspice.resolve())
        reversals(directory, args.mirch.resolve(), args.ngspice.resolve())
        terminals(directory, args.mirch.resolve(), args.ngspice.resolve())
        quiet_cycle(directory, args.mirch.resolve())
        gate_cycle(directory, args.mirch.resolve(), args.ngspice.resolve())
        mirror(directory, args.mirch.resolve(), args.ngspice.resolve(), args.report)
        for width in ("2u", "4u"):
            rough = ngspice(directory, args.ngspice.resolve(), width, "0.5p")
            ref = ngspice(directory, args.ngspice.resolve(), width, args.reference_step)
            compare(f"ngspice refinement Mp.w={width}", rough, ref, 0.1)
            base = mirch(directory, args.mirch.resolve(), width, False)
            fine = mirch(directory, args.mirch.resolve(), width, True)
            if args.report:
                print(json.dumps(dict(width=width, ngspice=ref, mirch=base, refined=fine)))
            compare(f"Mirch Mp.w={width}", base, ref, 1)
            compare(f"Mirch refined Mp.w={width}", fine, ref, 1)
            compare(f"Mirch refinement Mp.w={width}", base, fine, 0.5)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as e:
        raise SystemExit(f"BSIM4 circuit check failed: {e}")
