"""Compare pinned ASAP7 DC and switching against ngspice OSDI and Xyce ADMS."""
import argparse
from hashlib import sha256
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7 import cards
from models.osdi.build107 import MODULE
from models.noise import compare_inverter

# Use the same SI budgets and one-fifth refinement checks as CMG 111.
LIMITS = dict(fall=1e-13, rise=1e-13, charge=5e-18, peak=5e-4, trough=5e-4)
GATES = (0.0, 0.35, 0.7)
# Xyce's ADMS range literal 0.1*1.0e-9 rounds one ulp above 1e-10.
# Match only this diagnostic on the four matching NMOS cards.
BOUND = re.compile(
    r"Netlist warning in file case\.cir at or near line \d+\s+Device model "
    r"(NMOS_(?:LVT|RVT|SLVT|SRAM)): ADMSbsimcmg: Parameter EOTACC value "
    r"1e-10 out of\s+range\s+\[ 0\.1\*1\.0e-9,\s+\(\+inf\) \["
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def run(path, command, text, *, reject=None, xyce=False):
    (path / "case.cir").write_text(text)
    result = subprocess.run([*command, "case.cir"], cwd=path,
                            env=dict(os.environ, OMP_NUM_THREADS="1"),
                            capture_output=True, text=True, timeout=45)
    log = result.stderr + result.stdout
    if reject:
        require(result.returncode > 0 and reject in log, f"expected rejection {reject}, got {log[:500]}")
        return
    if xyce:
        require("BSIM-CMG FINFET v107.0.0" in log, f"missing Xyce 107 device {log[:600]}")
        log = BOUND.sub("", log)
    problem = re.search(r"^.*(?:warning|error:|unknown parameter|aborted|timestep too small).*$",
                        log, re.I | re.M)
    require(not result.returncode and not problem,
            f"{command[0]} status {result.returncode} {problem[0] if problem else log[:600]}")
    return result.stdout


def host(args, path, text, *options):
    result = json.loads(run(path, [args.mirch, "--osdi", "./model.osdi", *options], text))
    require(result["status"] == result["solve"] == "ok" and
            all(v["status"] == "ok" for v in result["results"].values()), f"bad solve {result}")
    return {key: item["value"] for key, item in result["results"].items()}


def xyce(args, path, corner, temp, circuit, analysis, signals):
    # Independent reader. Give Xyce the upstream comments, continuations
    # and original model/instance parameter placement, changing selectors only.
    source = cards.source(args.root, corner)
    source, levels = re.subn(r"\blevel\s*=\s*72\b", "level=107", source)
    source, versions = re.subn(r"\bversion\s*=\s*107\b", "", source)
    require(levels == versions == 8, "unexpected HSPICE model selectors")
    deck = f"""ASAP7 {corner}
.options device temp={temp}
{circuit}
{source}
{analysis}
.print {analysis.split()[0][1:]} format=csv precision=17 {signals}
.end
"""
    data = path / "case.cir.csv"
    data.unlink(missing_ok=True)
    run(path, [args.xyce], deck, xyce=True)
    return data.read_text().lower().replace(",", " ").splitlines()


def ngspice(args, path, corner, temp, circuit, instructions, signals, abstol="1e-12"):
    model = []
    for name, fields in cards.parse(cards.source(args.root, corner)).items():
        params = " ".join(f"{k}={v}" for k, v in fields.items())
        model.append(f".model {name} bsimcmg_107 (devtype={int(name.startswith('n'))} {params})")
    deck = f"""ASAP7 {corner}
.temp {temp}
{re.sub('^M', 'N', circuit, flags=re.M)}
{chr(10).join(model)}
.option method=gear maxord=2 reltol=1e-7 abstol={abstol} vntol=1e-9 chgtol=1e-23
.control
pre_osdi ./model.osdi
set numdgt=17
set wr_singlescale
set wr_vecnames
{instructions}
wrdata result.dat {signals}
.endc
.end
"""
    data = path / "result.dat"
    data.unlink(missing_ok=True)
    run(path, [args.ngspice, "-n", "-b"], deck)
    return data.read_text().lower().splitlines()


def compare(label, got, ref, limits, factor=1):
    require(got.keys() == ref.keys() == limits.keys(), f"{label} missing measurement")
    for name, limit in limits.items():
        require(abs(got[name] - ref[name]) <= factor * limit,
                f"{label} {name} got {got[name]:.17g}, expected {ref[name]:.17g} ± {factor*limit:.4g}")


def inspect(args, path, corner):
    deck = """.include process.inc
Vg g 0 0.7
Vd d 0 0.7
M0 d g 0 0 nmos_rvt
M1 d g 0 0 nmos_rvt l=19n nfin=5
M2 d g 0 0 pmos_lvt nfin=2
.op
.end
"""
    cmd = [args.mirch, "--osdi", "./model.osdi"]
    data = json.loads(run(path, [*cmd, "--inspect"], deck))
    for device, length, fins in zip(data["devices"][2:], (21e-9, 19e-9, 21e-9), (1, 5, 2), strict=True):
        require(device["level"] == 107 and math.isclose(device["l"], length) and device["nfin"] == fins
                and len(device["internal_nodes"]) == 4, f"bad CMG geometry {device}")
    fields = cards.parse(cards.source(args.root, corner))
    for name in ("nmos_rvt", "pmos_lvt"):
        actual = data["compact_models"][name]
        expected = {k: float(v) for k, v in fields[name].items()}
        require(actual["version"] == "107.0.0" and actual["parameters"] == expected,
                f"bad model data for {corner} {name}")
    if corner != "tt":
        return
    # Validate the full card on import, even when no MOS uses it.
    for card, error in (("111", "does not match"), ("107 rgatemod=1", "RGATEMOD"),
                        ("107 shmod=1", "shmod"), ("107 nqsmod=1", "nqsmod"),
                        ("107 devtype=0", "polarity"), ("107 madeup=1", "madeup"),
                        ("107 l=0", "bounds L"), ("107 lint=30n", "Fatal: Leff"),
                        ("107 eotacc=9.99e-11", "bounds EOTACC")):
        run(path, [*cmd, "--check"], f".model bad pmos (level={card})\n" + deck, reject=error)


def dc(args, path, corner, temp, fins):
    deck = ["Vdd vdd 0 0.7"]
    for i, name in enumerate(cards.DEVICES):
        pmos = name.startswith("p")
        src = "vdd" if pmos else "0"
        deck += [f"Vd{i} d{i} 0 {0 if pmos else 0.7}", f"M{i} d{i} g {src} {src} {name} nfin={fins}"]
    circuit = "\n".join(deck)
    label = f"{corner} {temp} C {fins} fins"
    names = [f"i(vd{i})" for i in range(len(cards.DEVICES))]
    signals = " ".join(names)
    bias = circuit + "\nVg g 0 0"
    xy = xyce(args, path, corner, temp, bias, ".dc Vg 0 0.7 0.35", signals)
    ng = ngspice(args, path, corner, temp, bias, "dc Vg 0 0.7 0.35", signals)
    require(len(xy) == len(ng) == len(GATES) + 1 and xy[0].split() == names and
            ng[0].split() == ["v-sweep", *names], f"{label} bad sweep")
    measures = "\n".join(f".measure {k} {s}" for k, s in zip(cards.DEVICES, names, strict=True))
    for gate, xline, nline in zip(GATES, xy[1:], ng[1:], strict=True):
        deck = f".temp {temp}\n{circuit}\nVg g 0 {gate}\n.include process.inc\n.op\n{measures}\n.end\n"
        ours = host(args, path, deck)
        voltage, *currents = map(float, nline.split())
        require(math.isclose(voltage, gate), f"ngspice gate {voltage} expected {gate}")
        ref = dict(zip(cards.DEVICES, map(float, xline.split()), strict=True))
        shared = dict(zip(cards.DEVICES, currents, strict=True))
        if args.report:
            print(json.dumps(dict(dc=label, gate=gate, mirch=ours, ngspice=shared, xyce=ref)))
        limits = {k: 1e-15 + 1e-9 * abs(v) for k, v in ref.items()}
        compare(f"{label} Vg={gate} Xyce", ours, ref, limits)
        compare(f"{label} Vg={gate} ngspice", ours, shared, limits)


def noise(args, path, corner, vt):
    for gate in (.30, .35, .40):
        circuit = f"""Vdd vdd 0 0.7
Vin in 0 {gate} ac 1
Mn out in 0 0 nmos_{vt} nfin=3
Mp out in vdd vdd pmos_{vt} nfin=3
Cload out 0 2f"""
        rows = ngspice(args, path, corner, 25, circuit,
                       "set sqrnoise\nnoise v(out) Vin dec 1 100 1e11\nsetplot noise1",
                       "onoise_spectrum inoise_spectrum", abstol="1e-15")
        ours = run(path, [args.mirch, "--osdi", "./model.osdi", "noise", "--input", "Vin",
                          "--band", "100", "1e11", "10", "--sampled"],
                   f".temp 25\n{circuit}\n.include process.inc\n.ac freq=1k\n.measure vout v(out) mag\n")
        compare_inverter(f"ASAP7 {corner} {vt} gate={gate} V", ours, rows, args.report)


def measures(lines, stop):
    require(lines and lines[0].split() == ["time", "v(out)", "i(vdd)"], f"bad transient columns {lines[:1]}")
    rows = [tuple(map(float, line.split())) for line in lines[1:]]
    require(rows and rows[0][0] == 0 and rows[0][1] > 0.35 and math.isclose(rows[-1][0], stop*1e-12)
            and all(math.isfinite(x) for row in rows for x in row), "incomplete reference waveform")
    edges, areas = [], []
    for (t0, v0, i0), (t, v, i) in pairwise(rows):
        require(t > t0, f"unordered reference at {t}")
        if v0 > 0.35 >= v or v0 < 0.35 <= v:
            edges.append(t0 + (t-t0)*(0.35-v0)/(v-v0))
        areas.append((t-t0)*(i0+i)/2)
    require(len(edges) == 2, f"expected two reference crossings, got {edges}")
    return dict(fall=edges[0], rise=edges[1], charge=math.fsum(areas),
                peak=max(r[1] for r in rows), trough=min(r[1] for r in rows))


def transient(args, path, corner, vt, fins=3, fast=False):
    pulse, stop, load = ("10p 10p 10p 40p", 120, 1) if fast else ("20p 50p 50p 200p", 600, 2)
    circuit = f"""Vdd vdd 0 0.7
Vin in 0 pulse(0 0.7 {pulse} 1n)
Mn out in 0 0 nmos_{vt} nfin=3
Mp out in vdd vdd pmos_{vt} nfin={fins}
Cload out 0 {load}f"""
    label = f"{corner} {vt} P={fins} load={load}f"
    trials = []
    for fine in (False, True):
        step = ("0.05p", "0.025p")[fine] if fast else ("0.2p", "0.1p")[fine]
        cap = ("0.2p", "0.1p")[fine] if fast else ("1p", "0.5p")[fine]
        rtol, atol = ("2e-6", "2e-9") if fine else ("1e-5", "1e-8")
        sig = "v(out) i(vdd)"
        xy = xyce(args, path, corner, 25, circuit,
                  f".tran {step} {stop}p 0 {step}\n.options timeint method=gear reltol=1e-7 abstol=1e-14", sig)
        # At 1 pA ngspice 47 exhausts the step size at the 60 ps corner
        # for the FF SRAM case. Use the same 2 pA on both time grids.
        abstol = "2e-12" if fast and corner == "ff" and vt == "sram" else "1e-12"
        ng = ngspice(args, path, corner, 25, circuit, f"tran {step} {stop}p 0 {step}", sig, abstol)
        ours = host(args, path, f""".temp 25
{circuit}
.include process.inc
.tran to={stop}p maxstep={cap} rtol={rtol} atol={atol}
.measure fall v(out) fall=1 level=0.35
.measure rise v(out) rise=1 level=0.35
.measure charge i(Vdd) integral
.measure peak v(out) max
.measure trough v(out) min
.end
""")
        trials.append(dict(mirch=ours, ngspice=measures(ng, stop), xyce=measures(xy, stop)))
    if args.report:
        print(json.dumps(dict(tran=label, coarse=trials[0], fine=trials[1])))
    for engine, first in trials[0].items():
        compare(f"{label} {engine} refinement", first, trials[1][engine], LIMITS, 0.2)
        compare(f"{label} {engine} vs Xyce", first, trials[1]["xyce"], LIMITS)
    compare(f"{label} Mirch vs ngspice", trials[0]["mirch"], trials[1]["ngspice"], LIMITS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("root", "mirch", "model", "ngspice", "xyce"):
        parser.add_argument(key, type=lambda path: Path(path).resolve())
    parser.add_argument("--stress", action="store_true", help="check all corners at 10 ps slew as well")
    parser.add_argument("--report", action="store_true", help="print measurements as JSON lines")
    args = parser.parse_args()
    cards.files(args.root)
    require(sha256(args.model.read_bytes()).hexdigest() == MODULE, "expected pinned OSDI from build107.py")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "model.osdi").symlink_to(args.model)
        for corner in cards.CORNERS:
            (path / "process.inc").write_text(cards.library(args.root, corner))
            inspect(args, path, corner)
            for temp, fins in ((25, 3), (-40, 1), (125, 5)):
                dc(args, path, corner, temp, fins)
            for vt in cards.FLAVORS:
                noise(args, path, corner, vt)
                transient(args, path, corner, vt)
                if args.stress or (corner, vt) in {("tt", "lvt"), ("ss", "sram")}:
                    transient(args, path, corner, vt, fast=True)
            if corner == "tt":
                for fins in (2, 5):
                    transient(args, path, corner, "rvt", fins=fins)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"ASAP7 checks failed: {e}")
