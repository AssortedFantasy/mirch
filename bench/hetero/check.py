#!/usr/bin/env python3
"""Measure charge fed into a low rail by a CMG driver and a Verilog-A clamp."""
import argparse
from itertools import pairwise
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from tools import models

# Xyce 7.10.0, independent ADMS CMG and native D, 0.1 ps step cap.
# --xyce replays the reference and checks its refinement.
REFERENCE = {
    "single": dict(fall=1.16594148835883e-10, rise=4.226634302213363e-10,
              backfeed=9.33631243672022e-15, supply=-1.0692680692296623e-14,
              high=0.7818602834164846, low=9.869443340189896e-09,
              rail_min=.15, rail_max=.15),
    "larger": dict(fall=1.18953315002909e-10, rise=4.2412914958664984e-10,
              backfeed=1.3924565541706209e-14, supply=-1.5716576283512627e-14,
              high=0.772455981736016, low=1.0030285763687634e-08,
              rail_min=.15, rail_max=.15),
    "weak": dict(fall=1.1888842298672372e-10, rise=4.239824822236218e-10,
              backfeed=9.344574530735887e-15, supply=-1.1137925586354522e-14,
              high=0.7815666383570584, low=1.7251185686524766e-08,
              rail_min=0.13244718477727424, rail_max=0.1826927382400239),
}
REFERENCE["split"] = REFERENCE["single"]
LIMITS = dict(fall=1e-13, rise=1e-13, backfeed=5e-18, supply=5e-18,
              high=5e-4, low=5e-4, rail_min=5e-4, rail_max=5e-4)
CASES = {"single": (1.5,), "larger": (3.0,), "split": (0.5, 1.0), "weak": (3.0,)}


def compiler_input():
    locations = [ROOT / "out/model-sources/openvaf.tgz",
                 ROOT / "out/process/cache/asap7/module-sources/openvaf.tgz",
                 ROOT.parent / "mirch-references/openvaf.tgz"]
    return next((p for p in locations if p.exists()), locations[0])


def run(work, command):
    p = subprocess.run(command, cwd=work, text=True, capture_output=True, timeout=30)
    if p.returncode or "warning" in (p.stderr + p.stdout).lower():
        raise ValueError(f"{command[0]} exit {p.returncode} {(p.stderr + p.stdout)[:600]}")
    return p.stdout


def close(label, actual, expected, limit):
    error = abs(actual - expected)
    if not error <= limit:
        raise ValueError(f"{label} got {actual}, expected {expected} within {limit:g}")
    return error


def compare(label, actual, expected, fraction=1):
    if actual.keys() != LIMITS.keys():
        raise ValueError(f"{label} unexpected measurements {list(actual)}")
    return {k: close(f"{label} {k}", actual[k], expected[k], fraction * tol)
            for k, tol in LIMITS.items()}


def xyce(work, exe, deck, step):
    # Set n*kT/q to 33 mV with Xyce 7.10.0's constants at its default 27 C.
    n = .033 / (300.15 * 1.3806226e-23 / 1.6021918e-19)
    circuit = deck.split(".tran")[0].replace("Npad", "Dpad")
    circuit = circuit.split(".model upper")[0]
    (work / "x.cir").write_text(circuit + f""".model upper d is=70f n={n} cjo=0.4f m=0 tt=3p
.options timeint method=gear reltol=1e-7 abstol=1e-14
.tran {step} 750p 0 {step}
.print tran format=csv precision=17 v(out) i(vrail) i(vdd) v(rail)
.end
""")
    samples = work / "x.cir.csv"
    samples.unlink(missing_ok=True)
    log = run(work, [exe, "x.cir"])
    header, *lines = samples.read_text().splitlines()
    if ("Xyce Release 7.10.0" not in log or "BSIM-CMG FINFET v111.2.1" not in log
            or header != "TIME,V(OUT),I(VRAIL),I(VDD),V(RAIL)"):
        raise ValueError(f"unexpected Xyce version, model or trace {header}")
    rows = [tuple(map(float, line.split(","))) for line in lines]
    if (not rows or rows[0][0] != 0 or rows[-1][0] != 750e-12 or rows[0][1] <= .4
            or not all(math.isfinite(x) for row in rows for x in row)):
        raise ValueError("incomplete or invalid Xyce transient")
    events, levels = [], {}
    for (t, v, _, _, _), (t1, v1, _, _, _) in pairwise(rows):
        if not t1 > t:
            raise ValueError("Xyce time did not advance")
        if v > .4 >= v1 or v < .4 <= v1:
            events.append(t + (t1-t)*(.4-v)/(v1-v))
        for name, at in (("high", 90e-12), ("low", 400e-12)):
            if t <= at < t1:
                levels[name] = v + (v1-v)*(at-t)/(t1-t)
    if len(events) != 2:
        raise ValueError(f"expected two Xyce crossings, got {events}")

    def charge(i):
        return math.fsum((b[0]-a[0])*(a[i]+b[i])/2 for a, b in pairwise(rows))

    return dict(fall=events[0], rise=events[1], backfeed=charge(2), supply=charge(3),
                rail_min=min(r[4] for r in rows), rail_max=max(r[4] for r in rows), **levels)


def solve(work, cmd, deck, report, *overrides, gradient=False):
    start = perf_counter()
    (work / "receiver.cir").write_text(deck)
    if gradient:
        cmd = [*cmd, "sensitivity", "--json", "--wrt", "Npad.area"]
    result = json.loads(run(work, [*cmd, "receiver.cir", *overrides]))
    if result["status"] != "ok" or result["solve"] != "ok":
        raise ValueError(f"Mirch failed {str(result)[:500]}")
    report["solved"] += 1
    readings = {}
    for k, v in result["results"].items():
        if v["status"] != "ok" or not math.isfinite(v["value"]):
            raise ValueError(f"{k} invalid measurement {v}")
        readings[k] = v["derivatives"]["Npad.area"] if gradient else v["value"]
        if not math.isfinite(readings[k]):
            raise ValueError(f"{k} nonfinite derivative")
    report["solver_seconds"] += perf_counter() - start
    return readings


def edit(deck, old, new):
    if deck.count(old) != 1:
        raise ValueError(f"expected one {old!r} in receiver.cir")
    return deck.replace(old, new)


def receiver(name, areas):
    pads = [f"Npad out rail upper area={areas[0]}"]
    if len(areas) == 2:
        pads.append(f"Npad2 out rail upper area={areas[1]}")
    wave = edit((HERE / "receiver.cir").read_text(), "Npad out rail upper area=1.5", "\n".join(pads))
    if name == "weak":
        wave = edit(wave, "Vrail rail 0 0.15",
                    "Vrail regulator 0 0.15\nRrail regulator rail 1k\nCrail rail 0 20f")
    return wave


def check_area(work, cmd, name, area, bias, op, wave, case, report):
    # At fixed voltage, adding one unit of clamp area adds I / A amperes
    # from out to rail. Probe the opposite current direction at 1 Hz.
    probe = edit(bias, "0.3 ac 1", "0.3") + """Itest rail out 0 ac 1
.ac freq=1
.measure out v(out) real
.measure rail i(Vrail) real
.measure rv v(rail) real
"""
    response = solve(work, cmd, probe, report)
    predicted = {k: -v * case["dc"]["rail"] / area for k, v in response.items()}
    dc = solve(work, cmd, op, report, gradient=True)
    case["area"] = dict(dc=dc, predicted=predicted)
    for key in ("out", "rail", "rv"):
        close(f"DC area {key}", dc[key], predicted[key], 1e-15 + 1e-7*abs(predicted[key]))

    if name != "weak":
        return
    # Change the actual clamp, allowing the time grid and bias to move.
    ac = bias + """.ac freq=10G
.measure gain v(out) real
.measure current i(Vrail) imag
"""
    tran = wave.split(".measure high")[0] + ".end\n"
    for tag, deck, tol, keys in (
            ("ac", ac, 2e-5, {"gain", "current"}),
            ("tran", tran, 1e-3, {"fall", "rise", "backfeed", "supply"})):
        gradient = solve(work, cmd, deck, report, gradient=True)
        record = case["area"][tag] = dict(gradient=gradient)
        for h in (.01, .005):
            plus = solve(work, cmd, deck, report, f"Npad.area={area+h}")
            minus = solve(work, cmd, deck, report, f"Npad.area={area-h}")
            if not gradient.keys() == plus.keys() == minus.keys() == keys:
                raise ValueError(f"incomplete {tag} area measurements")
            diff = record[str(h)] = {k: (plus[k]-minus[k])/(2*h) for k in plus}
            for key, slope in diff.items():
                close(f"{tag} area {key} h={h}", gradient[key], slope, tol*abs(slope))


def check_case(work, args, name, areas, report):
    modules = [args.cmg, work / "clamp.osdi"]
    if name == "split":
        modules.reverse()
    cmd = [args.mirch, "--osdi", modules[0], "--osdi", modules[1]]
    wave = receiver(name, areas)
    bias = edit(wave.split(".tran")[0], "pulse(0 0.8 100p 10p 10p 300p 1n)", "0.3 ac 1")
    op = bias + """.op
.measure out v(out)
.measure rail i(Vrail)
.measure rv v(rail)
"""
    dc = solve(work, cmd, op, report)
    ac = solve(work, cmd, bias + """.ac freq=10G
.measure vr v(out) real
.measure vi v(out) imag
.measure rr v(rail) real
.measure ri v(rail) imag
.measure ir i(Vrail) real
.measure ii i(Vrail) imag
""", report)
    # KCL at the clamp cathode, including the optional local reservoir.
    # The differential capacitance includes the derivative of diffusion charge.
    area = sum(areas)
    v = dc["out"] - dc["rv"]
    current = area * 70e-15 * math.expm1(v/.033)
    g = (current + area * 70e-15) / .033
    y = complex(g, math.tau * 1e10 * (area * .4e-15 + 3e-12 * g))
    gain = complex(ac["vr"], ac["vi"])
    rail = complex(ac["rr"], ac["ri"])
    bypass = 1j * math.tau * 1e10 * 20e-15 * rail if name == "weak" else 0
    if not .72 < dc["out"] < .8 or not -.5 < gain.real < -.1:
        raise ValueError(f"{name} driver off bias {dc} {ac}")
    dc_error = close(f"{name} DC A", dc["rail"], current, 1e-11)
    ac_error = close(f"{name} AC A", complex(ac["ir"], ac["ii"]) + bypass, y*(gain-rail), 1e-11)
    if name == "larger":
        # Edit the instance on the command line, then refine a fresh deck.
        actual = solve(work, cmd, (HERE / "receiver.cir").read_text(), report, "Npad.area=3")
    else:
        actual = solve(work, cmd, wave, report)
    tight = edit(wave, "maxstep=1p rtol=1e-5 atol=1e-8", "maxstep=0.5p rtol=2e-6 atol=2e-9")
    refined = solve(work, cmd, tight, report)
    case = report["cases"][name] = dict(dc=dc, ac=ac, dc_error_A=dc_error, ac_error_A=ac_error,
                                        transient=actual, refined=refined)
    case["refinement"] = compare(name + " refinement", actual, refined, .2)
    case["absolute_error"] = compare(name, actual, REFERENCE[name])
    if args.sensitivity:
        check_area(work, cmd, name, area, bias, op, wave, case, report)
    if args.xyce:
        coarse = xyce(work, args.xyce, wave, "0.2p")
        fine = case["xyce"] = xyce(work, args.xyce, wave, "0.1p")
        compare(name + " Xyce refinement", coarse, fine, .2)
        compare(name + " Xyce replay", fine, REFERENCE[name], .2)
        compare(name + " vs Xyce", actual, fine)


def reject_invalid(work, args):
    deck = (HERE / "receiver.cir").read_text()
    cmd = [args.mirch, "--osdi", args.cmg]
    for bad, modules, expected in (
            (deck, [], "rail_clamp"),
            (edit(deck, "area=1.5", "areax=1.5"), ["--osdi", work / "clamp.osdi"], "areax")):
        (work / "bad.cir").write_text(bad)
        result = subprocess.run([*cmd, *modules, "bad.cir"], cwd=work, capture_output=True,
                                text=True, timeout=30)
        if result.returncode <= 0 or expected not in result.stderr.lower():
            raise ValueError(f"expected rejection naming {expected}, got {result.returncode} "
                             f"{result.stderr[:300]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--cmg", type=Path, default=ROOT / "out/models/ng/bsimcmg.osdi")
    parser.add_argument("--openvaf", type=Path, default=compiler_input(), help="pinned archive or executable")
    parser.add_argument("--xyce", type=Path, help="replay reference with Xyce 7.10.0")
    parser.add_argument("--sensitivity", action="store_true", help="check area derivatives")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    start = perf_counter()
    report = dict(requested=4*len(CASES), solved=0, errors=[], cases={}, limits=LIMITS, solver_seconds=0.)
    if args.sensitivity:
        report["requested"] += 2*len(CASES) + 10
    label = "setup"
    try:
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            args.mirch = args.mirch.absolute()
            if args.xyce:
                args.xyce = args.xyce.absolute()
            args.cmg = args.cmg.absolute()
            models.checked(args.cmg, models.GENERIC_CMG)
            exe = models.compiler(args.openvaf, work)
            run(work, [exe, "--target_cpu", "generic", HERE / "clamp.va", "-o", "clamp.osdi"])
            for label, areas in CASES.items():
                check_case(work, args, label, areas, report)
            label = "invalid input"
            reject_invalid(work, args)
    except (OSError, ValueError, KeyError, TypeError, OverflowError, subprocess.SubprocessError) as e:
        report["errors"].append(f"{label} {e}")
    report["seconds"] = perf_counter() - start
    report["peak_child_kib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    report["verified"] = not report["errors"] and report["solved"] == report["requested"]
    if args.json:
        print(json.dumps(report, allow_nan=False))
    elif not report["verified"]:
        print(*report["errors"], file=sys.stderr)
    return int(not report["verified"])


if __name__ == "__main__":
    raise SystemExit(main())
