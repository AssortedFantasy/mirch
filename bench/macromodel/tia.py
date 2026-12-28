"""Verify photodiode amplifier recovery and passband at three temperatures."""
import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "python")]
from bench.macromodel.run import MODEL, SHA, candidate, run_ngspice
from bench.refpaths import examples_directory, ngspice_executable
from bench.unfamiliar.reference import read_deck, read_wave, spice_input
from mirch import CaseError, WorkerError, ask_many, study

# Include 1 kHz and exactly 800 kHz. Run all 121 points even after a failed gate.
HZ = range(1000, 2041001, 17000)
AC = """.ac freq=1000
.measure gain v(out) mag
.measure phase v(out) phase
.end
"""
GLINT = """.tran to=4200n maxstep=5n
.measure dark v(out) at=150n
.measure input_min v(inv) min from=200n to=900n
.measure flash v(out) max from=200n to=900n
.measure rebound v(out) min from=710n to=2700n
.measure residual v(out) at=2700n
.measure ready_low v(out) min from=2600n to=2700n
.measure ready_high v(out) max from=2600n to=2700n
.measure pulse v(out) max from=2710n to=3500n
.end
"""
LIMITS = {"gain_ohm": 0.1, "phase_deg": 0.001, "transient_V": 100e-6}


def circuit(kind, temp, ac):
    """Identical electrical cards in both engines, including the part file."""
    drive = ("0 ac 1" if ac else
             "pwl(0 0 200n 0 205n 250u 705n 250u 710n 0 2710n 0 2715n 10u 3215n 10u 3220n 0 4200n 0)")
    extra, plus = "", "0"
    if kind == "shunt":
        extra = "Dsh 0 inv barrier\n.model barrier d (is=10n n=1.05 eg=0.69 xti=2)\n"
    elif kind in ("single", "pair"):
        plus = "balance"
        limiter = "D1 out inv pn" if kind == "single" else "D1 out tap pn\nD2 tap inv pn"
        extra = f"""Rbalance balance 0 47k
{limiter}
.model pn d (is=1e-14)
Cstray out inv 0.5p
"""
    return f"""* Photocurrent receiver
.temp {temp}
Vhigh vp 0 5
Vlow vn 0 -5
Isensor pad 0 {drive}
Rdark pad 0 100meg
Cjunction pad 0 15p
Lbond pad inv 2n
Rfb out inv 47k
Cfb out inv 4.7p
{extra}Xamp {plus} inv vp vn out TL072
.include {MODEL}
"""


def reference(ng, cwd, cards, ac, refined):
    cards += ".options klu gmin=" + ("1e-16" if refined else "1e-14") + "\n"
    if not ac:
        _, settings, measures = read_deck(GLINT)
        text, probes = spice_input(([cards], settings, measures), "gear", .05 if refined else .1, True)
        run_ngspice(ng, cwd, text)
        return read_wave(cwd / "wave.dat", "gear", probes, settings, measures)
    run_ngspice(ng, cwd, cards + f""".options reltol=1e-9 vntol=1e-10 abstol=1e-14
.ac lin {len(HZ)} {HZ[0]} {HZ[-1]}
.control
set numdgt=17
set wr_singlescale
set wr_vecnames
run
wrdata wave.dat v(out)
quit
.endc
.end
""")
    with (cwd / "wave.dat").open() as data:
        if data.readline().split() != ["frequency", "v(out)", "v(out)"]:
            raise ValueError("unexpected AC probes")
        points = []
        for freq, row in zip(HZ, data, strict=True):
            f, x, y = map(float, row.split())
            if f != freq:
                raise ValueError(f"expected {freq} Hz, got {f}")
            z = complex(x, y)
            points.append((abs(z), math.degrees(cmath.phase(z))))
        return points


def sweep(mirch, cwd, deck, row):
    path = cwd / "job.cir"
    path.write_text(deck)
    points, errors = [], []
    with study(path, mirch=mirch, timeout=30) as base:
        for f, ans in zip(HZ, ask_many(base.edit("ac.freq", f) for f in HZ), strict=True):
            if isinstance(ans, CaseError):
                errors.append(f"{f} Hz {ans}")
                continue
            points.append((ans.value("gain", "V"), ans.value("phase", "deg")))
            row["solved"] += 1
    if errors:
        raise ValueError(f"{len(errors)} AC failures, first at {errors[0]}")
    return points


def summarize(values, ac):
    if ac:
        if len(values) != len(HZ) or not all(
                mag > 0 and math.isfinite(mag) and math.isfinite(phase) for mag, phase in values):
            raise ValueError("invalid AC trace")
        gain = values[0][0]
        db = [20 * math.log10(mag / gain) for mag, _ in values]
        low = min(db[:HZ.index(800000) + 1])
        return {"gain_ohm": gain, "peak_dB": max(db), "at_800k_dB": db[HZ.index(800000)],
                "passband_min_dB": low, "accept": max(db) <= 1 and low >= -10 * math.log10(2)}
    if set(values) != set(read_deck(GLINT)[2]) or not all(math.isfinite(v) for v in values.values()):
        raise ValueError("invalid transient measurements")
    ready = max(abs(values[k]) for k in ("dark", "ready_low", "ready_high")) <= .020
    ok = ready and .4 <= values["pulse"] <= .5
    return {**values, "accept": ok}


def discrepancy(values, fine, ac):
    if ac:
        pairs = list(zip(values, fine, strict=True))
        return {label: max((abs(a[i] - b[i]), f) for f, (a, b) in zip(HZ, pairs, strict=True))
                for i, label in enumerate(("gain_ohm", "phase_deg"))}
    return {"transient_V": max((abs(v - fine[k]), k) for k, v in values.items())}


def run_case(row, args, model, kind, temp, ac):
    row["stage"] = "mirch"
    start = time.monotonic()
    cards = circuit(kind, temp, ac)
    deck = cards + (AC if ac else GLINT)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            cwd = Path(tmp)
            (cwd / MODEL).write_bytes(model)
            values = sweep(args.mirch, cwd, deck, row) if ac else candidate(args.mirch, cwd, deck)
        row["mirch"] = summarize(values, ac)
        row["solved"] = row["requested"]
    finally:
        row["mirch_s"] = time.monotonic() - start
    row["deck_sha256"] = hashlib.sha256(deck.encode()).hexdigest()
    readings = {"mirch": values}
    for label in ("coarse", "fine"):
        row["stage"] = label
        with tempfile.TemporaryDirectory() as tmp:
            cwd = Path(tmp)
            (cwd / MODEL).write_bytes(model)
            readings[label] = reference(args.ngspice, cwd, cards, ac, label == "fine")
        row[label] = summarize(readings[label], ac)
    for label, scale in (("coarse", .2), ("mirch", 1)):
        row["stage"] = label + "_comparison"
        errors = discrepancy(readings[label], readings["fine"], ac)
        key = "reference_movement" if label == "coarse" else "absolute_error"
        row[key] = {metric: error for metric, (error, _) in errors.items()}
        row[key + "_at"] = {metric: where for metric, (_, where) in errors.items()}
        for metric, (error, where) in errors.items():
            if error > scale * LIMITS[metric]:
                raise ValueError(f"{metric} error {error} at {where} exceeds {scale * LIMITS[metric]}")
        if row[label]["accept"] != row["fine"]["accept"]:
            raise ValueError("design decisions differ")
    if row["fine"]["accept"] != row["predicted_accept"]:
        raise ValueError("reference decision differs from the recorded design prediction")
    row["stage"] = "verified"


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as src:
        while chunk := src.read(1024 * 1024):
            result.update(chunk)
    return result.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=examples_directory() / "optran/models" / MODEL)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    args.ngspice = ngspice_executable(parser, args.ngspice)
    args.mirch = args.mirch.resolve()
    try:
        model = args.model.read_bytes()
        if hashlib.sha256(model).hexdigest() != SHA:
            parser.error(f"expected SHA-256 {SHA} for {args.model}")
        binaries = {"mirch_sha256": digest(args.mirch), "ngspice_sha256": digest(args.ngspice)}
    except OSError as exc:
        parser.error(f"{exc}. See bench/macromodel/README.md")
    cases, errors = {}, []
    for kind in ("bare", "shunt", "single", "pair"):
        for temp in (-40, 27, 125):
            for ac in (True, False):
                key = f"{kind}/{temp}C/{'ac' if ac else 'glint'}"
                expected = not (kind == "shunt" and temp == 125) if ac else (
                    kind == "pair" or (kind != "bare" and temp != 125))
                row = cases[key] = {"requested": len(HZ) if ac else 1, "solved": 0,
                                    "predicted_accept": expected}
                try:
                    run_case(row, args, model, kind, temp, ac)
                except (OSError, KeyError, TypeError, ValueError, CaseError, WorkerError,
                        subprocess.TimeoutExpired) as exc:
                    errors.append(f"{key} {row['stage']} {exc}")
                    print(errors[-1], file=sys.stderr)
    if digest(args.mirch) != binaries["mirch_sha256"] or digest(args.ngspice) != binaries["ngspice_sha256"]:
        parser.error("executable changed during the run")
    report = {**binaries, "model_sha256": SHA, "limits": LIMITS, "cases": cases,
              "verified": not errors, "errors": errors,
              "requested": sum(r["requested"] for r in cases.values()),
              "solved": sum(r["solved"] for r in cases.values()),
              "seconds": sum(r["mirch_s"] for r in cases.values()),
              "peak_child_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
