"""Check a sizing study against fresh native solves and raw SKY130 wrappers."""
import argparse
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.pdk import skyfamily
from bench.session.study import study
from replay import run

DEVICE = "nfet_01v8"
TAG = "sky130_fd_pr__" + DEVICE
# W and L in nm, finger count, parallel copies, °C, gate bias in mV,
# frequency in MHz. Cross shared cuts, retune and restore the base design.
POINTS = [
    (650, 150, 1, 1, 25, 900, 100),
    (650, 150, 1, 1, 25, 900, 1000),
    (650.5, 150, 1, 1, 25, 900, 1000),
    (651.5, 150, 1, 1, 25, 900, 1000),
    (651.5, 180.5, 1, 2, 85, 820, 5000),
    (651.5, 181.5, 1, 2, 85, 820, 5000),
    (651.5, 181.5, 1, 2, 85, 820, 100),
    (1000, 180, 1, 3, 0, 950, 1000),
    (2600, 625, 2, 2, 25, 1100, 1000),
    (650, 150, 1, 1, 25, 900, 100),
]
PROBES = ("out_re", "out_im", "supply_re", "supply_im", "drive_re", "drive_im")
CIRCUIT = """Vdd rail 0 1.8
Vin src 0 {bias}m ac 1
Rs src g 200
Rd rail out 5k
Cgd g out 1f
Cload out 0 20f
.temp {temp}
"""
CHECKED = f"""models fab from "models.inc"
net rail, src, g, out
vdd = V(rail, 0, 1.8V)
vin = V(src, 0, 900mV, ac=1V)
rs = R(src, g, 200Ohm)
rd = R(rail, out, 5kOhm)
cgd = C(g, out, 1fF)
load = C(out, 0, 20fF)
dut = MOS(d=out, g=g, s=0, b=0, model=fab.{TAG}, w=650nm, l=150nm, m=1,
          ad=0[um^2], as=0[um^2], pd=0nm, ps=0nm, nrd=0, nrs=0,
          sa=0nm, sb=0nm, sd=0nm, nf=1)
tone = ac(freq=100MHz, temperature=298.15K)
out_re = real(tone.v(out))
out_im = imag(tone.v(out))
supply_re = real(tone.i(vdd.p))
supply_im = imag(tone.i(vdd.p))
drive_re = real(tone.i(vin.p))
drive_im = imag(tone.i(vin.p))
"""


def raw(work, args, corner, point):
    w, l, nf, copies, temp, bias, freq = point
    folder = args.root / "pr/cells" / DEVICE
    # Explicit copies exercise m independently of wrapper conventions.
    devices = "".join(f"X{i} out g 0 0 {TAG} w={w/1000:.8g} l={l/1000:.8g} nf={nf}\n"
                      for i in range(copies))
    (work / "raw.cir").write_text(f"""Loaded SKY130 amplifier
.option scale=1u klu reltol=1e-10 abstol=1e-15 vntol=1e-10
.include "{folder}/{TAG}__{corner}.corner.spice"
.include "{folder}/{TAG}__mismatch.corner.spice"
{CIRCUIT.format(temp=temp, bias=bias)}{devices}.control
set numdgt=17
set wr_singlescale
set wr_vecnames
ac lin 1 {freq}Meg {freq}Meg
wrdata wave v(out) i(vdd) i(vin)
.endc
.end
""")
    wave = work / "wave"
    wave.unlink(missing_ok=True)
    run(work, [args.ngspice, "-n", "-b", "raw.cir"])
    header, line = wave.read_text().splitlines()
    hz, *values = map(float, line.split())
    if header.split() != "frequency v(out) v(out) i(vdd) i(vdd) i(vin) i(vin)".split() or hz != freq*1e6:
        raise ValueError(f"unexpected AC data {header} {line}")
    return dict(zip(PROBES, values, strict=True))


def native(work, args, point):
    w, l, nf, copies, temp, bias, freq = point
    (work / "fresh.cir").write_text(f""".include models.inc
{CIRCUIT.format(temp=temp, bias=bias)}M1 out g 0 0 {TAG} w={w}n l={l}n m={copies} nf={nf} ad=0 as=0 pd=0 ps=0 nrd=0 nrs=0 sa=0 sb=0 sd=0
.ac freq={freq}Meg
.measure out_re v(out) real
.measure out_im v(out) imag
.measure supply_re i(Vdd) real
.measure supply_im i(Vdd) imag
.measure drive_re i(Vin) real
.measure drive_im i(Vin) imag
""")
    result = json.loads(run(work, [args.mirch, "fresh.cir"]))["results"]
    return {key: result[key]["value"] for key in PROBES}


def compare(work, args, corner, report):
    (work / "models.inc").write_text(skyfamily.library(args.root, corner, [DEVICE]))
    path = work / "stage.mi"
    path.write_text(CHECKED)
    with study(path, mirch=args.mirch) as base:
        for i, point in enumerate(POINTS):
            w, l, nf, copies, temp, bias, freq = point
            design = base
            if i != len(POINTS) - 1:
                design = (base.edit("dut.w", f"{w}nm").edit("dut.l", f"{l}nm")
                          .edit("dut.nf", nf).edit("dut.m", copies)
                          .edit("tone.temperature", f"{temp+273.15}K")
                          .edit("vin.value", f"{bias}mV").edit("tone.freq", f"{freq}MHz"))
            answer = design.ask()
            stats = answer.row["stats"]
            if i and point[:-1] == POINTS[i-1][:-1]:
                if stats["elaboration"] != "frequency" or stats["newton"]:
                    raise ValueError(f"{point} expected to reuse bias on retune")
            bound = {key: answer.value(key, "V" if key.startswith("out") else "A") for key in PROBES}
            fresh, reference = native(work, args, point), raw(work, args, corner, point)
            if report:
                report.write(json.dumps(dict(corner=corner, point=point, study=bound,
                                             native=fresh, raw=reference), allow_nan=False) + "\n")
            for key in PROBES:
                unit = "V" if key.startswith("out") else "A"
                if not math.isclose(bound[key], fresh[key], rel_tol=1e-11,
                                    abs_tol=1e-13 if unit == "V" else 1e-17):
                    raise ValueError(f"{point} {key} study {bound[key]} fresh {fresh[key]} {unit}")
                if not math.isclose(bound[key], reference[key], rel_tol=1e-8,
                                    abs_tol=1e-9 if unit == "V" else 1e-13):
                    raise ValueError(f"{point} {key} study {bound[key]} raw {reference[key]} {unit}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--mirch", type=Path, required=True)
    parser.add_argument("--ngspice", type=Path, required=True)
    parser.add_argument("--corner", choices=skyfamily.CORNERS)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    args.root, args.ngspice, args.mirch = args.root.resolve(), args.ngspice.resolve(), args.mirch.resolve()
    if '"' in str(args.root):
        parser.error("quote in raw ngspice include path")
    report = args.report.open("x") if args.report else None
    try:
        for corner in [args.corner] if args.corner else skyfamily.CORNERS:
            with TemporaryDirectory() as tmp:
                try:
                    compare(Path(tmp), args, corner, report)
                except (ValueError, OSError, KeyError, RuntimeError) as exc:
                    parser.error(f"--corner {corner} {exc}")
    finally:
        if report:
            report.close()


if __name__ == "__main__":
    main()
