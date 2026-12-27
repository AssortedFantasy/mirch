"""Export paired launch-relative NAND traces for bench/decision/threshold.py.

Each JSON line carries A-late and B-late waveforms in seconds and volts.
The metadata file records physical conditions, numerical controls and hashes.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
from itertools import product
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from study import prepare, verify_binding
from cases import Case, deck
from check import raw_wave, verify_models
from measure import crossing, measure
from sky130 import CORNERS, MANIFEST, PDK, PINS, require

HERE = Path(__file__).resolve().parent
# Maximum step (ps), relative tolerance, absolute voltage tolerance (V).
# The independent raw deck builder sets ngspice's options.
CONTROLS = {
    "mirch": {"coarse": (5, 1e-5, 1e-8), "fine": (1, 1e-6, 1e-9)},
    "ngspice": {"coarse": (5, 1e-5, 1e-10), "fine": (2, 1e-6, 1e-10)},
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def execute(work, command):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1")
    p = subprocess.run(command, cwd=work, env=env, capture_output=True, text=True, timeout=90)
    require(p.returncode == 0, f"exit {p.returncode} {p.stderr[:900]} {p.stdout[:300]}")
    return p


def checked(work, exe, path, case, resolution):
    step, rel, absolute = CONTROLS["mirch"][resolution]
    p = execute(work, [exe, path, "--experiment", "late_" + case.pin, "--trace", "wave",
                       f"ramp={case.ramp_ps}ps", f"tran.temperature={case.temp_c + 273}.15K",
                       f"tran.maxstep={step}ps", f"tran.rtol={rel}", f"tran.atol={absolute}V"])
    report = json.loads(p.stdout)
    require(report["status"] == "ok", report.get("error", "incomplete measurements"))
    columns = {"time": "time", "input": "v(input)", "y": "v(out)",
               "supply": "i(power)", "load": "i(load.probe)"}
    wave = {key: [] for key in columns}
    with (work / "wave").open() as stream:
        rows = csv.reader(stream)
        header = next(rows)
        indices = [(wave[k], header.index(name)) for k, name in columns.items()]
        for row in rows:
            for values, i in indices:
                values.append(float(row[i]))
    return wave, {k: v["value"] for k, v in report["results"].items()}, digest(path)


def raw(work, exe, pdk, case, resolution):
    path = work / "case.cir"
    path.write_text(deck(pdk, case, "raw", fine=resolution == "fine"))
    p = execute(work, [exe, "-n", "-b", path.name])
    log = p.stdout + p.stderr
    issue = re.search(r"^.*(?:warning:|error:|unrecognized|unknown parameter|aborted).*$",
                      log, re.I | re.M)
    require(issue is None, issue[0][:600] if issue else "")
    require("Using KLU" in log and (work / "wave").is_file(), log[-800:])
    verify_models(pdk, case, log)
    return raw_wave(work / "wave", case), None, digest(path)


def waveform(args, pdk, folder, case, engine, resolution):
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        if engine == "mirch":
            wave, observed, source = checked(work, args.mirch, folder / "nand.mi", case, resolution)
        else:
            wave, observed, source = raw(work, args.ngspice, pdk, case, resolution)
        trace = digest(work / "wave")

    # Validate the complete record before trimming. The PDK measurement
    # helper checks endpoints, time order, rail voltages, crossing counts
    # and signed load charge. It interpolates the trace independently.
    values, details = measure(case, wave)
    times, y = wave["time"], wave["y"]
    launch = crossing(times, wave["input"], case.vdd/2, True, "input")
    if observed:
        for key, x in (("launch", launch), ("delay", values["delay"])):
            require(abs(observed[key] - x) <= 1e-18, f"reported {key} disagrees with trace")
    # Keep every segment until first passage below the lowest level
    # of interest. Never interpolate, smooth or resample the output.
    end = next(i for i, v in enumerate(y) if v <= 0.30) + 1
    points = [[t - launch, v] for t, v in zip(times[:end], y[:end], strict=True)]
    require(all(a[0] < b[0] for a, b in zip(points, points[1:])), "launch shift collapsed samples")
    info = dict(launch_s=launch, midpoint_delay_s=values["delay"], samples=len(times),
                retained=end, load_residual_C=details["load_residual"],
                source_sha256=source, raw_trace_sha256=trace)
    return points, info


def pair(job):
    args, pdk, folder, corner, temp, ramp, engine, resolution = job
    name = f"{corner}/{temp}/{ramp}/{engine}/{resolution}"
    row = {"name": name}
    metadata = {}
    for pin in "AB":
        case = Case("nand2", pin=pin, corner=corner, temp_c=temp, ramp_ps=ramp, load_ff=10)
        try:
            row[pin.lower()], metadata[pin] = waveform(args, pdk, folder, case, engine, resolution)
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            raise ValueError(f"{name} late_{pin} {exc}") from exc
    return name, json.dumps(row, separators=(",", ":"), allow_nan=False), metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="verified SKY130 files from bench/pdk/sky130.py")
    parser.add_argument("output", type=Path, help="new .jsonl file")
    parser.add_argument("--mirch", required=True, type=Path)
    parser.add_argument("--ngspice", required=True, type=Path)
    parser.add_argument("--corner", choices=CORNERS, nargs="+", default=CORNERS)
    parser.add_argument("--temperature", type=int, nargs="+", default=[-40, 27, 125], help="Celsius")
    parser.add_argument("--ramp", type=int, nargs="+", default=[300, 100], help="picoseconds")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    output = args.output.resolve()
    meta = output.with_name(output.name + ".meta.json")
    if output.exists() or meta.exists():
        parser.error("choose a new output file")
    for axis in (args.corner, args.temperature, args.ramp):
        if len(axis) != len(set(axis)):
            parser.error("avoid duplicate corner, temperature or ramp selections")
    if min(args.temperature) < -273 or min(args.ramp) <= 0 or args.jobs < 1:
        parser.error("use positive jobs and ramp times and temperatures above absolute zero")
    args.mirch = args.mirch.resolve()
    args.ngspice = args.ngspice.resolve()
    version = execute(HERE, [args.ngspice, "--version"]).stdout
    require("ngspice-47" in version, "expected ngspice 47")
    pdk = PDK(args.cache)
    hashes = {"mirch": digest(args.mirch), "ngspice": digest(args.ngspice)}
    # tools/models.py installs a launcher next to its actual solver.
    for sibling in ("bin/solver", "solver"):
        path = args.mirch.parent / sibling
        if path.is_file():
            hashes[sibling] = digest(path)
    info = dict(pdk=PINS, manifest_sha256=digest(MANIFEST), executables_sha256=hashes,
                ngspice_version=version.strip(), supply_V=1.8, load_F=10e-15, stop_s=1e-8,
                controls_step_ps_rtol_atol_V=CONTROLS, launch_V=0.9, threshold_V=[0.36, 1.44],
                study_sha256=digest(Path(__file__)), libraries={}, traces={})
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        root = Path(temp)
        for corner in args.corner:
            folder = root / corner
            cards = prepare(pdk, folder, corner)
            verify_binding(args.mirch, folder / "nand.mi", cards)
            info["libraries"][corner] = dict(cards=cards, sha256=digest(folder / "process.inc"))
        cases = product(args.corner, args.temperature, args.ramp, CONTROLS, ("coarse", "fine"))
        jobs = ((args, pdk, root / c, c, *opts) for c, *opts in cases)
        with (root / "curves").open("w") as file, ProcessPoolExecutor(args.jobs) as pool:
            for name, line, record in pool.map(pair, jobs):
                print(line, file=file)
                info["traces"][name] = record
        info["curves_sha256"] = digest(root / "curves")
        (root / "metadata").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")
        (root / "metadata").rename(meta)
        (root / "curves").rename(output)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        sys.exit(f"Threshold trace export failed. {exc}")
