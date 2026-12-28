"""Check IHP SG13G2 LV MOS against ngspice using the original .lib sections and X devices."""

import argparse
from itertools import pairwise
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from build import EXTRA_FILES, FILES, MODULES, checked, compile_lv, verify_modules
from models.noise import compare_inverter


PINS = "dgsb"
# Absolute errors in seconds, coulombs and volts. Keep one fifth for refinement.
LIMITS = dict(fall=1e-13, rise=1e-13, charge=5e-18, peak=5e-4, trough=5e-4)


def run(path, command, text):
    (path / "case.cir").write_text(text)
    p = subprocess.run([*command, "case.cir"], cwd=path, capture_output=True,
                       text=True, timeout=30)
    log = p.stderr + p.stdout
    issue = re.search(r"^.*(?:warning:|error:|unknown parameter|aborted|timestep too small).*$",
                      log, re.I | re.M)
    if p.returncode or issue:
        raise ValueError(f"{command[0]} status {p.returncode} {issue[0] if issue else log[:800]}")
    return p.stdout


def mirch(args, path, text):
    result = json.loads(run(path, [args.mirch, "--osdi", "./psp103.osdi"], text))
    if (result["status"] != "ok" or result["solve"] != "ok" or
            any(v["status"] != "ok" for v in result["results"].values())):
        raise ValueError(f"failed Mirch solve or measurement {result}")
    return {k: v["value"] for k, v in result["results"].items()}


def ngspice(args, path, corner, text, commands):
    # Both modules are needed to parse the unmodified .lib without warnings.
    return run(path, [args.ngspice, "-n", "-b"], f"""SG13G2
.lib cornerMOSlv.lib mos_{corner}
{text}
.control
pre_osdi ./psp103.osdi
pre_osdi ./psp103_nqs.osdi
set numdgt=17
{commands}
.endc
.end
""")


def compare(args, label, ours, ref, limits, fraction=1):
    if args.report:
        print(json.dumps(dict(case=label, actual=ours, expected=ref)))
    if ours.keys() != ref.keys() or ref.keys() != limits.keys():
        raise ValueError(f"{label} missing results {ours} vs {ref}")
    for key, limit in limits.items():
        if not math.isfinite(ref[key]) or not abs(ours[key]-ref[key]) <= fraction*limit:
            raise ValueError(f"{label} {key} got {ours[key]:.17g}, expected "
                             f"{ref[key]:.17g} ± {fraction*limit:.4g}")


def mos(path, pins, corner, polarity, w, l, ng=1, pre=1):
    name, card, fields = compile_lv(path, corner, polarity, w, l, ng, pre)
    return (f"{card}\nM{polarity} {pins} {name} {fields}\n",
            f"X{polarity} {pins} sg13_lv_{polarity}mos w={w} l={l} ng={ng} pre_layout={pre}\n")


def transistor(args, path, corner, polarity, temp, ng, pre, volts):
    label = f"{corner} {polarity}mos {temp} C ng={ng} pre_layout={pre}"
    source = f".temp {temp}\n"
    for k, v in zip(PINS, volts, strict=True):
        source += f"V{k} {k} 0 {v}" + (" ac 1" if k == "g" else "") + "\n"
    m, x = mos(path, "d g s b", corner, polarity, 1.2e-6, 180e-9, ng, pre)
    probes = "print " + " ".join(f"i(v{k})" for k in PINS)
    log = ngspice(args, path, corner, source+x+".option reltol=1e-9 abstol=1e-15 vntol=1e-11",
                  f"op\n{probes}\nac lin 1 1e9 1e9\n{probes}")
    rows = re.findall(r"^i\(v([dgsb])\) = (\S+)$", log, re.M)
    if "".join(k for k, _ in rows) != PINS*2:
        raise ValueError(f"{label} incomplete ngspice DC/AC results {log[-500:]}")
    ref = {"i"+k: float(v) for k, v in rows[:4]}
    for k, value in rows[4:]:
        ref["real"+k], ref["imag"+k] = map(float, value.split(","))
    dc = "".join(f".measure i{k} i(V{k})\n" for k in PINS)
    ac = "".join(f".measure {p}{k} i(V{k}) {p}\n" for k in PINS for p in ("real", "imag"))
    ours = mirch(args, path, source+m+".op\n"+dc)
    ours.update(mirch(args, path, source+m+".ac freq=1G\n"+ac))
    compare(args, label, ours, ref, {k: 1e-15 + 1e-8*abs(v) for k, v in ref.items()})


def noise(args, path, corner):
    mn, xn = mos(path, "out in 0 0", corner, "n", 1e-6, 130e-9)
    mp, xp = mos(path, "out in vdd vdd", corner, "p", 2e-6, 130e-9)
    for gate in (.55, .60, .65):
        source = f".temp 27\nVdd vdd 0 1.2\nCload out 0 5f\nVin in 0 {gate} ac 1\n"
        data = path / "noise.dat"
        data.unlink(missing_ok=True)
        ngspice(args, path, corner, source+xn+xp+".option reltol=1e-9 abstol=1e-15 vntol=1e-11",
                "set wr_singlescale\nset wr_vecnames\nset sqrnoise\nnoise v(out) Vin dec 1 100 1e11\n"
                "setplot noise1\nwrdata noise.dat onoise_spectrum inoise_spectrum")
        ours = run(path, [args.mirch, "--osdi", "./psp103.osdi", "noise", "--input", "Vin",
                          "--band", "100", "1e11", "10", "--sampled"],
                   source+mn+mp+".ac freq=1k\n.measure vout v(out) mag\n")
        compare_inverter(f"SG13G2 {corner} gate={gate} V", ours, data.read_text().splitlines(), args.report)


def measure(path):
    header, *lines = path.read_text().splitlines()
    if header.lower().split() != ["time", "v(out)", "i(vdd)"]:
        raise ValueError(f"unexpected ngspice columns {header}")
    rows = [tuple(map(float, line.split())) for line in lines]
    if (not rows or rows[0][0] != 0 or not math.isclose(rows[-1][0], 750e-12)
            or not all(math.isfinite(v) for row in rows for v in row)):
        raise ValueError("truncated or nonfinite ngspice trace")
    events, charge = [], []
    for (t0, v0, i0), (t, v, i) in pairwise(rows):
        if t <= t0:
            raise ValueError(f"unordered trace at {t}")
        if v0 > 0.6 >= v or v0 < 0.6 <= v:
            events.append(t0 + (t-t0)*(0.6-v0)/(v-v0))
        charge.append((t-t0)*(i0+i)/2)
    if len(events) != 2 or rows[0][1] <= 0.6:
        raise ValueError(f"expected falling then rising edge, got {events}")
    return dict(fall=events[0], rise=events[1], charge=math.fsum(charge),
                peak=max(v for _, v, _ in rows), trough=min(v for _, v, _ in rows))


def inverter(args, path):
    mn, xn = mos(path, "out in 0 0", "tt", "n", 1e-6, 130e-9)
    mp, xp = mos(path, "out in vdd vdd", "tt", "p", 2e-6, 130e-9)
    source = ".temp 27\nVdd vdd 0 1.2\nCload out 0 5f\nVin in 0 "
    dc = source + "0.6\n"
    log = ngspice(args, path, "tt", dc+xn+xp+".option reltol=1e-9 abstol=1e-15 vntol=1e-11",
                  "op\nprint v(out) i(vdd)")
    values = re.findall(r"^(?:v\(out\)|i\(vdd\)) = (\S+)$", log, re.M)
    voltage, current = map(float, values)
    ours = mirch(args, path, dc+mn+mp+".op\n.measure out v(out)\n.measure supply i(Vdd)\n")
    compare(args, "inverter DC", ours, dict(out=voltage, supply=current), dict(out=1e-6, supply=1e-11))

    wave = source + "pulse(0 1.2 100p 10p 10p 300p 1n)\n"
    readings = """.measure fall v(out) fall=1 level=0.6
.measure rise v(out) rise=1 level=0.6
.measure charge i(Vdd) integral
.measure peak v(out) max
.measure trough v(out) min
"""
    cases = []
    for index, step in enumerate(("0.2p", "0.1p")):
        # At 1e-13 A ngspice 47 stalled on the first input edge.
        ngspice(args, path, "tt", wave+xn+xp+".option method=gear maxord=2 reltol=1e-7 "
                "abstol=1e-12 vntol=1e-9 chgtol=1e-23",
                f"set wr_singlescale\nset wr_vecnames\ntran {step} 750p 0 {step}\nwrdata wave{index} v(out) i(vdd)")
        ref = measure(path / f"wave{index}")
        # The tighter run stalls at the first edge without GP charge in
        # the driver interpolation scale.
        tol = ("maxstep=1p rtol=1e-5 atol=1e-8", "maxstep=0.5p rtol=2e-6 atol=2e-9")[index]
        ours = mirch(args, path, wave+mn+mp+f".tran to=750p {tol}\n"+readings)
        cases.append((ours, ref))
    for index, engine in enumerate(("Mirch", "ngspice")):
        compare(args, engine+" refinement", cases[0][index], cases[1][index], LIMITS, 0.2)
    compare(args, "inverter vs refined ngspice", cases[0][0], cases[1][1], LIMITS)


def guardrails(args, path):
    # The second M line must be checked even if a prior instance has
    # cached a setup for the same model, polarity and L.
    name, card, fields = compile_lv(path, "tt", "n", 1e-6, 130e-9)
    fixture = (f"Vd d 0 1.2\nVg g 0 0.6\nM1 d g 0 0 {name} {fields}\n"
               f"M2 d g 0 0 {name} {fields}\n.op\n.measure current i(Vd)\n")
    plugin = ["--osdi", "./psp103.osdi"]
    deck = card + "\n" + fixture
    info = json.loads(run(path, [args.mirch, *plugin, "--inspect"], deck))
    model = info["compact_models"][name]
    if (model["version"] != "103.8.2" or model["parameters"]["level"] != 104 or
            model["parameters"]["fixed_ngcon"] != 2 or
            len(model["parameters"]) != 381):
        raise ValueError("unexpected PSP103VA card inspection")

    def reject(text, expected, *opts, module=plugin, status=1):
        (path / "reject.cir").write_text(text)
        p = subprocess.run([args.mirch, *module, "reject.cir", *opts], cwd=path,
                           capture_output=True, text=True, timeout=30)
        if p.returncode != status or expected not in p.stderr:
            raise ValueError(f"expected {expected!r} rejection, got {p.returncode}: {p.stderr[:500]}")

    reject(deck, "PSP103VA", module=[])
    # NQS loads as a separate descriptor. The requested QS card still
    # fails at binding when the matching descriptor is missing.
    reject(deck, "PSP103VA", module=["--osdi", "./psp103_nqs.osdi"])
    reject(deck, "Regenerate the card", "M2.w=2u")
    reject(deck, "Regenerate the card", "M2.l=180n")
    reject(deck.replace("type=+1", "type=0"), "type=1 or type=-1")
    reject(deck.replace("fixed_nf=1", "fixed_nf=1.5"), "integer for nf")
    reject(deck.replace("fixed_ngcon=", "ngcon="), "Wrong scope")
    reject(".model bad psp103va type=1 fixed_w=1u fixed_l=130n bogus=0\n"+deck, "bogus")

    def reject_inputs(reason, *values):
        try:
            compile_lv(path, *values)
        except ValueError as e:
            if reason in str(e):
                return
            raise
        raise ValueError(f"expected rejection for {values}")

    reject_inputs("polarity", "tt_mismatch", "n", 1e-6, 130e-9)
    reject_inputs("positive integer", "tt", "p", 1e-6, 130e-9, 1.5)
    reject_inputs("W/ng", "tt", "n", 250e-9, 130e-9, 2)
    # Damage only a temporary copy, after the reference has finished.
    with (path / "sg13g2_moslv_mod.lib").open("ab") as f:
        f.write(b"* changed wrapper\n")
    reject_inputs("wrong SHA256", "tt", "n", 1e-6, 130e-9)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("mirch", "tech", "osdi", "ngspice"):
        parser.add_argument(field, type=lambda value: Path(value).resolve())
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        for name, digest in (FILES | EXTRA_FILES).items():
            (path / name).write_bytes(checked(args.tech / "ngspice/models" / name, digest))
        for name in MODULES:
            shutil.copyfile(args.osdi / name, path / name)
        verify_modules(path)
        for corner, temp, ng, pre in (("tt", 27, 1, 1), ("ff", -40, 2, 1), ("ss", 125, 3, 1),
                                      ("fs", 27, 4, 0), ("sf", 27, 3, 0)):
            noise(args, path, corner)
            transistor(args, path, corner, "n", temp, ng, pre, (1, 0.8, 0.1, 0))
            transistor(args, path, corner, "p", temp, ng, pre, (0.2, 0.4, 1.1, 1.2))
        # Even fingers produce unequal diffusion areas. Reverse both devices.
        transistor(args, path, "tt", "n", 27, 2, 1, (0.1, 0.8, 1, 0))
        transistor(args, path, "tt", "p", 27, 2, 1, (1.1, 0.4, 0.2, 1.2))
        inverter(args, path)
        guardrails(args, path)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"SG13G2 check failed: {e}")
