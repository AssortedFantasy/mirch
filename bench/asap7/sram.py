"""Verify latch selection, challenged reads and slow-corner writes in a four-cell column."""
import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "python")]
from bench.asap7.check import MODULE, require
from bench.asap7.sram_ref import read, write_then_read
from mirch import CaseError, WorkerError, ask_many, study


# Results in volts from ngspice 47, sram_ref.py, at 90 ps. Values for
# the gate offset and instance shifts are independent experiments.
SPOTS = [(1, 1, 1, 90), (1, 3, 1, 90)]
GRID = list(product((1, 2), (1, 2, 3), (1, 2, 3, 4), (90, 130, 180, 250)))
REFERENCE = {
    (1, "gate"): dict(peak=.1773178629124715, sense=.22846228432669535,
                     q=2.7267304507238775e-7, qb=.7699988787507527),
    (3, "gate"): dict(peak=.7699995472555704, sense=-.06410735488343944,
                     q=.7699995472555698, qb=3.7897581112167344e-7),
    (1, "delvto"): dict(peak=.17731786998361407, sense=.22846188277983326,
                       q=2.7286275755525235e-7, qb=.7699988741754263),
    (3, "delvto"): dict(peak=.7699995480643081, sense=-.06410766332785245,
                       q=.7699995480643078, qb=3.786751042733627e-7),
    (3, "nominal"): dict(peak=.305751564048906, sense=.3115269121904316,
                         q=4.716466998148931e-7, qb=.7699995492988357),
    (3, "n1"): dict(peak=.3143914252644668, sense=.2933202850635253,
                    q=4.770620159096221e-7, qb=.769998799619161),
    (3, "p1"): dict(peak=.30643348641712903, sense=.3097364613948708,
                    q=4.723418998873112e-7, qb=.7699995240652154),
}


def trials(base, full):
    # Keep the 192-solve grid with a 45 mV gate offset comparable across
    # revisions. Also exercise the actual CMG instance fields at both ends.
    for high in (0, 700):
        op = base.experiment("standby").edit("rail", "700mV").edit("kit.section", "tt")
        yield ("standby", high, "nominal"), op.edit("initial", f"{high}mV").edit("skew", "0V")
    for mode, section, rail in [("read", "ff", "770mV"), ("write", "ss", "630mV")]:
        start = base.experiment(mode).edit("kit.section", section).edit("rail", rail)
        variants = {"gate": GRID if full else SPOTS, "delvto": SPOTS}
        if mode == "read":
            for control in ("nominal", "n1", "p1"):
                variants[control] = [SPOTS[1]]
        for mismatch, sizes in variants.items():
            for up, access, down, width in sizes:
                design = (start.edit("pullup", up).edit("access", access)
                          .edit("pulldown", down).edit("width", f"{width}ps"))
                if mismatch != "gate":
                    design = design.edit("skew", "0V")
                    for device in ("n1", "p1"):
                        if mismatch in (device, "delvto"):
                            design = design.edit(f"dut.{device}.delvto", "-45mV")
                yield (mode, (up, access, down, width), mismatch), design


def verify(key, answer, report, refs):
    mode, design, mismatch = key
    if not answer.complete:
        missing = [f"{k} {v['status']}" for k, v in answer.row["results"].items() if v["status"] != "ok"]
        raise ValueError(", ".join(missing))

    def voltage(name):
        return answer.value(name, "V")

    if mode == "standby":
        q, qb = voltage("q_hold"), voltage("qb_hold")
        target = design/1000
        require(abs(q-target) < 1e-5 and abs(qb-(.7-target)) < 1e-5,
                f"wrong TT bias {q}, {qb} V")
        report["standby"].append(dict(q=q, qb=qb, draw_A=-answer.value("draw", "A")))
        return
    rail = .77 if mode == "read" else .63
    require(voltage("before") > .8*rail, "incorrect state before word-line launch")
    for neighbor in ("idle_a", "idle_c", "idle_d"):
        require(voltage(neighbor) > .8*rail, f"lost idle cell {neighbor}")
    q, qb = voltage("q_end"), voltage("qb_end")
    sample = dict(access=design[1], mismatch=mismatch)
    if mode == "write":
        delay = answer.value("delay", "s")
        require(0 < delay <= design[3]*1e-12, f"late write {delay} s")
        require(voltage("q_close") < .25*rail and voltage("qb_close") > .75*rail,
                "write incomplete at WL fall")
        require(q < .15*rail and qb > .85*rail, f"write lost after release {q}, {qb} V")
        if design in SPOTS:
            report["write"].append(dict(**sample, delay_s=delay))
        report["writes"] += 1
        return

    # A transient excursion, a wrong bit after deselection and a failed
    # solve are three different outcomes. Only this sizing should flip.
    expected_flip = design[:3] == (1, 3, 1) and mismatch in ("gate", "delvto")
    margin, sense = voltage("margin"), voltage("sense")
    flipped = margin < 0 and q > .8*rail and qb < .2*rail
    retained = margin > 0 and q < .2*rail and qb > .8*rail and sense >= .075
    require(flipped if expected_flip else retained,
            f"unexpected read q={q}, qb={qb}, margin={margin}, sense={sense} V")
    report["flips" if flipped else "retained"] += 1
    if design in SPOTS:
        observed = dict(peak=voltage("peak"), sense=sense, q=q, qb=qb)
        ref = refs[design[1], mismatch]
        error = max(abs(observed[k]-ref[k]) for k in ref)
        report["read"].append(dict(**sample, **observed, max_error_V=error))
        require(error <= 5e-4, f"read differs from ngspice by {error} V")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    parser.add_argument("--process", type=Path, default=ROOT / "out/process/asap7-corners")
    parser.add_argument("--ngspice", type=Path, help="rerun seven independent reads and two write-precharge-read cycles")
    parser.add_argument("--full", action="store_true", help="include all 192 sizing and pulse cases")
    parser.add_argument("--json", action="store_true", help="emit JSON with SI measurements and individual failures")
    args = parser.parse_args()
    start = time.perf_counter()
    report = dict(solved=0, requested=201 if args.full else 13, errors=[], flips=0, retained=0,
                  writes=0, standby=[], read=[], write=[],
                  reference="ngspice 47, seven FF reads, shared BSIM-CMG 107 OSDI",
                  reference_seconds=0.0, replayed=False)
    errors = report["errors"]
    try:
        process = args.process.resolve()
        module = process / "process.osdi"
        require(sha256(module.read_bytes()).hexdigest() == MODULE, "expected pinned CMG 107 module")
        refs = REFERENCE
        if args.ngspice:
            then = time.perf_counter()
            try:
                refs = {k: read(args.ngspice.resolve(), process, *k) for k in REFERENCE}
                report["cycles"] = [write_then_read(args.ngspice.resolve(), process, n) for n in (1, 3)]
                report["replayed"] = True
            finally:
                report["reference_seconds"] = time.perf_counter()-then
        with tempfile.TemporaryDirectory() as tmp:
            deck = Path(tmp) / "sram.mi"
            shutil.copyfile(Path(__file__).with_suffix(".mi"), deck)
            (deck.parent / "process.lib").symlink_to(process / "process.lib")
            with study(deck, mirch=args.mirch, osdi=module, experiment="read") as base:
                cases = dict(trials(base, args.full))
                require(len(cases) == report["requested"], "missing workload cases")
                for key, answer in zip(cases, ask_many(cases.values()), strict=True):
                    if isinstance(answer, CaseError):
                        errors.append(f"{key} {answer}")
                        continue
                    report["solved"] += 1
                    try:
                        verify(key, answer, report, refs)
                    except (ValueError, KeyError) as error:
                        errors.append(f"{key} {error}")
    except (OSError, ValueError, IndexError, WorkerError, subprocess.SubprocessError) as error:
        errors.append(str(error))
    report["verified"] = not errors and report["solved"] == report["requested"]
    report["seconds"] = time.perf_counter()-start-report["reference_seconds"]
    if args.json:
        print(json.dumps(report, allow_nan=False))
    else:
        print(f"{report['solved']}/{report['requested']} solved in {report['seconds']:.3f} s, "
              f"{report['retained']} retained, {report['flips']} destructive reads, "
              f"{report['writes']} writes")
        if report["read"]:
            peak = max(v["max_error_V"] for v in report["read"])
            print(f"{len(report['read'])} FF reads checked against ngspice, max error {peak*1e6:.3f} µV")
        for cycle in report.get("cycles", []):
            print(f"ngspice cycle, {cycle['access']} access fins, "
                  f"Q from {cycle['q_before_V']:.6g} V before read to {cycle['q_end_V']:.6g} V")
        for error in errors:
            print(error, file=sys.stderr)
    return int(not report["verified"])


if __name__ == "__main__":
    sys.exit(main())
