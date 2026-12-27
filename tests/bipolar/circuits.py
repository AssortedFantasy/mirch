"""Check common-emitter gain and saturation recovery against ngspice 47."""

import argparse
from bisect import bisect_left
from itertools import pairwise, product
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile


CASES = Path(__file__).with_name("cases")
FREQUENCIES = ("1", "100k", "1Meg", "10Meg", "100Meg")
OP_PROBES = dict(out="v(out)", base="v(b)", emitter="v(e)",
                 drive="i(vin)", supply="i(vcc)")
# Fixed absolute budgets. The two crossing times are also the delays within
# these budgets since the drive midpoints are exactly 21 ns and 273 ns.
TRAN_LIMITS = dict(turn_on=20e-12, turn_off=20e-12, vce_sat=150e-6,
                   drive_out=100e-9, rail_charge=80e-15, rail_high=150e-6)
TRAN_UNITS = dict(turn_on="s", turn_off="s", vce_sat="V", drive_out="A",
                  rail_charge="C", rail_high="V")


def compare(label, actual, expected, limits, fraction=1.0):
    if actual.keys() != expected.keys() or actual.keys() != limits.keys():
        raise ValueError(f"{label} incomplete measurements {actual.keys()}")
    for key, x in actual.items():
        y, limit = expected[key], limits[key]*fraction
        if not abs(x-y) <= limit:
            raise ValueError(f"{label} {key} got {x:.17g}, expected {y:.17g} ± {limit:g}")


def run(directory, executable, args, deck):
    path = directory / "input.cir"
    path.write_text(deck)
    proc = subprocess.run([executable, *args, path], cwd=directory, text=True,
                          capture_output=True, timeout=30, env=dict(os.environ, OMP_NUM_THREADS="1"))
    if proc.returncode or re.search(r"(?im)^\s*(error|fatal|warning)", proc.stderr):
        raise ValueError(f"{executable.name} failed {proc.stderr[:600]}\n{proc.stdout[-600:]}")
    return proc.stdout


def mirch(directory, exe, deck, units):
    data = json.loads(run(directory, exe, [], deck))
    if data["status"] != "ok" or data["solve"] != "ok":
        raise ValueError(f"Mirch case failed {data}")
    results = data["results"]
    for name, unit in units.items():
        item = results[name]
        if item["status"] != "ok" or item["unit"] != unit or not math.isfinite(item["value"]):
            raise ValueError(f"invalid measurement {name} {item}")
    return {k: r["value"] for k, r in results.items()}


def ng_gain(directory, exe, devices, reltol):
    commands = ["op", "print " + " ".join(OP_PROBES.values())]
    for f in FREQUENCIES:
        commands += [f"ac lin 1 {f} {f}", "print v(out) i(vin)"]
    deck = devices + f".option reltol={reltol} abstol=1e-16 vntol=1e-11 gmin=1e-16\n"
    deck += ".control\nset numdgt=17\n" + "\n".join(commands) + "\n.endc\n.end\n"
    text = run(directory, exe, ["-n", "-b"], deck)
    values = re.findall(r"^([vi]\(\w+\)) = (\S+)$", text, re.M)
    names = list(OP_PROBES.values()) + ["v(out)", "i(vin)"]*len(FREQUENCIES)
    if [k for k, _ in values] != names:
        raise ValueError(f"missing amplifier reference samples {text[-500:]}")
    output = {k: float(values[i][1]) for i, k in enumerate(OP_PROBES)}
    for i, (_, pair) in enumerate(values[len(OP_PROBES):]):
        re_part, im_part = map(float, pair.split(","))
        label = ("gain", "drive")[i % 2] + "_" + FREQUENCIES[i//2]
        output[label+"_re"], output[label+"_im"] = re_part, im_part
    return output


def amplifier(directory, exe, ng, report):
    text = (CASES / "amplifier.cir").read_text()
    for polarity, temp in product(("npn", "pnp"), (-40, 27, 125)):
        label = f"{polarity} {temp} C"
        devices, suffix = text.split(".ac freq=1Meg")
        devices += f".temp {temp}\n"
        if polarity == "pnp":
            # Mirror all DC biases. An unchanged AC perturbation has the
            # same complex transfer for complementary device parameters.
            devices = devices.replace(" npn ", " pnp ").replace(" 0 5\n", " 0 -5\n")
            devices = devices.replace(" 0 1.04 ", " 0 -1.04 ")
        coarse = ng_gain(directory, ng, devices, "1e-7")
        ref = ng_gain(directory, ng, devices, "1e-10")
        limits = {k: 5e-6*abs(y) + (1e-11 if k.startswith(("drive", "supply")) else 2e-8)
                  for k, y in ref.items()}
        compare(f"ngspice {label} refinement", coarse, ref, limits, 0.1)
        op = ".op\n" + "".join(f".measure {k} {v}\n" for k, v in OP_PROBES.items())
        units = {k: "V" if v.startswith("v") else "A" for k, v in OP_PROBES.items()}
        got = mirch(directory, exe, devices + op, units)
        for f in FREQUENCIES:
            ac = mirch(directory, exe, devices + ".ac freq=" + f + suffix,
                       dict(gain_re="V", gain_im="V", drive_re="A", drive_im="A"))
            for key, value in ac.items():
                quantity, part = key.split("_")
                got[f"{quantity}_{f}_{part}"] = value
        compare(label, got, ref, limits)
        h = 1e-5
        center = 1.04 if polarity == "npn" else -1.04

        def bias(v):
            return mirch(directory, exe, devices.replace(f" {center} ac ", f" {v} ac ") + op, units)

        slope = (bias(center+h)["out"] - bias(center-h)["out"])/(2*h)
        if not math.isclose(got["gain_1_re"], slope, rel_tol=1e-6):
            raise ValueError(f"{label} DC slope {slope} vs AC {got['gain_1_re']}")
        if report:
            print(json.dumps(dict(amplifier=polarity, temp=temp, mirch=got, ngspice=ref, dc_slope=slope)))


def ng_switch(directory, exe, devices, step):
    # Full-resolution accepted samples avoid the rounding of .measure output.
    deck = devices + f""".option gmin=1e-16 method=gear maxord=2 reltol=1e-8 abstol=1e-15 vntol=1e-10 chgtol=1e-21
.control
set numdgt=17
set wr_vecnames
set wr_singlescale
tran {step} 600n 0 {step}
wrdata trace-{step}.dat v(out) i(vin) i(vcc)
.endc
.end
"""
    run(directory, exe, ["-n", "-b"], deck)
    lines = (directory / f"trace-{step}.dat").read_text().splitlines()
    if not lines or lines[0].split() != ["time", "v(out)", "i(vin)", "i(vcc)"]:
        raise ValueError("missing switch reference header")
    rows = [tuple(map(float, line.split())) for line in lines[1:]]
    if not rows or rows[0][0] != 0 or abs(rows[-1][0]-600e-9) > 1e-20:
        raise ValueError("truncated switch reference")
    edges, integrals = [], []
    if not all(math.isfinite(z) for row in rows for z in row):
        raise ValueError("nonfinite switch reference")
    for (a, va, _, ia), (b, vb, _, ib) in pairwise(rows):
        if b <= a:
            raise ValueError(f"invalid trace segment at {a}")
        if va > 2.5 >= vb or va < 2.5 <= vb:
            edges.append(a + (b-a)*(2.5-va)/(vb-va))
        integrals.append((b-a)*(ia+ib)/2)
    if len(edges) != 2 or rows[0][1] <= 2.5:
        raise ValueError(f"expected one falling then one rising edge, got {edges}")

    def at(t, col):
        i = bisect_left(rows, t, key=lambda row: row[0])
        x, y = rows[i-1], rows[i]
        return x[col] + (y[col]-x[col])*(t-x[0])/(y[0]-x[0])

    peak = max(row[2] for row in rows if row[0] >= 274e-9)
    return dict(turn_on=edges[0], turn_off=edges[1], vce_sat=at(250e-9, 1),
                drive_out=max(at(274e-9, 2), peak), rail_charge=math.fsum(integrals),
                rail_high=rows[-1][1])


def switch(directory, exe, ng, report):
    storage = []
    for tr in ("0", "15n"):
        text = (CASES / "switch.cir").read_text().replace(" tr=15n ", f" tr={tr} ")
        devices = text.partition(".tran")[0]
        # Distinct directories preclude reuse of a stale reference waveform.
        case = directory / tr
        case.mkdir()
        coarse = ng_switch(case, ng, devices, "100p")
        ref = ng_switch(case, ng, devices, "25p")
        compare(f"ngspice TR={tr} refinement", coarse, ref, TRAN_LIMITS, 0.1)
        fine_text = text.replace("maxstep=0.25n rtol=1e-5 atol=1e-8",
                                 "maxstep=0.125n rtol=2e-6 atol=2e-9")
        if fine_text == text:
            raise ValueError("update refinement settings in switch check")
        base = mirch(case, exe, text, TRAN_UNITS)
        fine = mirch(case, exe, fine_text, TRAN_UNITS)
        if report:
            print(json.dumps(dict(tr=tr, mirch=base, refined=fine, ngspice=ref,
                                  off_delay_s=base["turn_off"]-273e-9,
                                  rail_energy_j=-5*base["rail_charge"])))
        compare(f"TR={tr}", base, ref, TRAN_LIMITS)
        compare(f"refined TR={tr}", fine, ref, TRAN_LIMITS)
        compare(f"Mirch TR={tr} refinement", base, fine, TRAN_LIMITS, 0.5)
        storage.append(base["turn_off"])
    if storage[1]-storage[0] <= 50e-9:
        raise ValueError(f"reverse transit time did not delay recovery {storage}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("ngspice", type=Path)
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        params = Path(tmp), args.mirch.resolve(), args.ngspice.resolve(), args.report
        amplifier(*params)
        switch(*params)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError, subprocess.SubprocessError) as error:
        raise SystemExit(f"bipolar circuit check failed. {error}")
