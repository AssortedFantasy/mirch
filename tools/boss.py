"""Run complete design questions through the same scripts used for individual replays."""
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from bench.pdk import multiplier
from bench.refpaths import examples_directory
from mirch._worker import WorkerError, decode


ROOT = Path(__file__).resolve().parents[1]
RUNNERS = {
    "intermod": "noise/intermod.py",
    "lna": "noise/lna.py",
    "link": "line/backplane.py",
    "buck": "power/buck.py",
    "tia": "macromodel/tia.py",
    "ota": "pdk/ota.py",
    "sram": "asap7/sram.py",
    "mul4": "pdk/multiplier.py",
    "mul8": "pdk/multiplier.py",
}


def add_options(parser):
    p = parser.add_argument_group("multi-device workflows")
    p.add_argument("--boss", nargs="*", metavar="CASE",
                   help="run all design checks or select among " + ", ".join(RUNNERS))
    p.add_argument("--process", type=Path, help="trusted process directory including native OSDI modules")
    p.add_argument("--tl072", type=Path, help="path to TL072.301 for the TIA")
    p.add_argument("--full", action="store_true", help="use full SRAM and buck sweeps")
    p.add_argument("--jobs", type=int, help="worker count for the buck sweep")
    p.add_argument("--method", choices=("sdirk2", "bdf"), help="request a multiplier integrator")
    p.add_argument("--control", choices=multiplier.CONTROLS, help="multiplier step controls (default trial)")


def prerequisites(name, args, models):
    """Report unavailable inputs before launching a campaign or loading any module."""
    if name in ("lna", "tia") and not args.ngspice:
        yield "supply --ngspice with ngspice 47"
    if args.ngspice and name not in ("mul4", "mul8", "buck") and not os.access(args.ngspice, os.X_OK):
        yield f"missing executable {args.ngspice}"
    if name == "tia" and not args.tl072.is_file():
        yield f"supply --tl072 (missing {args.tl072})"
    if name in ("mul4", "mul8", "sram", "ota"):
        engine = "bsim4" if name == "ota" else "osdi"
        if not models.get(engine):
            yield f"build lacks {engine}"
        if args.process is None:
            yield "supply --process with trusted process inputs"
        else:
            if name == "ota":
                paths = [args.process / "cache/sky130/pr"]
            elif name == "sram":
                paths = [args.process / "asap7-corners" / f"process.{ext}" for ext in ("osdi", "lib")]
            else:
                root = args.process / "fins"
                paths = [root / "process.json", root / "process.osdi", *multiplier.includes(root)]
            for path in paths:
                if not path.exists():
                    yield f"missing {path}"


def command(name, args, output):
    cmd = [sys.executable, ROOT / "bench" / RUNNERS[name], "--mirch", args.mirch]
    if name in ("mul4", "mul8"):
        cmd += ["tran", "--asap7", args.process / "fins", "--width", name[-1],
                "--power-up", "--controls", args.control, "--report", output]
        if args.method:
            cmd += ["--method", args.method]
    elif name == "tia":
        cmd += ["--model", args.tl072, "--report", output]
    elif name == "sram":
        cmd += ["--process", args.process / "asap7-corners", "--json"]
    elif name == "ota":
        cmd += ["--cache", args.process / "cache/sky130", "--adjoint"]
    elif name == "buck":
        cmd += ["--jobs", str(args.jobs), "--json"]
    elif name == "link":
        cmd += ["--json"]
    if args.full and name in ("buck", "sram"):
        cmd += ["--full"]
    if args.ngspice and name not in ("mul4", "mul8", "buck"):
        cmd += ["--ngspice", args.ngspice]
    return list(map(str, cmd))


def product_report(data):
    """Apply the original timing, charge and voltage limits against offline Gear traces."""
    head, case, tail = [decode(line) for line in data.splitlines()]
    meta, row, summary = head["meta"], case["case"], tail["summary"]
    width = meta["width"]
    reference = decode((ROOT / "bench/pdk/multiplier-gear.json").read_bytes())
    saved = reference["cases"][str(width)]
    if (head["requested"] != 1 or meta["offset_ps"] != 500
            or (row["a"], row["b"], row["after"]) != (saved["a"], saved["b"], saved["after"])
            or meta["inputs_sha256"] != reference["inputs_sha256"]):
        raise ValueError("powered multiplier differs from the reference inputs")
    if any(saved["refinement"][k] > v for k, v in multiplier.BUDGETS.items()):
        raise ValueError("reference refinement outside budget")
    solved = int(row.get("reply", {}).get("solve") == "ok")
    report = dict(requested=1, solved=solved, seconds=row["wall_s"], errors=[], verified=False,
                  case=row, peak_child_rss_kib=summary["max_child_kib"],
                  peak_may_be_inherited=summary["peak_may_be_inherited"], meta=meta)
    if row["status"] != "ok" or summary.get("invalidated"):
        report["errors"].append(row.get("detail") or summary.get("invalidated") or row["status"])
        return report
    errors = multiplier.deltas(row, saved, width)
    report.update(absolute_error=errors, limits=multiplier.BUDGETS, refinement=saved["refinement"],
                  reference_sha256=reference["ngspice_sha256"])
    for metric, value in errors.items():
        if value > multiplier.BUDGETS[metric]:
            report["errors"].append(f"{metric} error {value} exceeds {multiplier.BUDGETS[metric]}")
    report["verified"] = not report["errors"]
    return report


def grade(report, code):
    """An exit code alone establishes neither coverage nor independent agreement."""
    n, solved, seconds = report["requested"], report["solved"], report["seconds"]
    errors, checked = report["errors"], report["verified"]
    if (type(n) is not int or type(solved) is not int or n < 1 or not 0 <= solved <= n
            or type(seconds) not in (float, int) or not math.isfinite(seconds) or seconds < 0
            or not isinstance(errors, list) or type(checked) is not bool):
        raise ValueError("invalid campaign counts, timing or verification fields")
    if errors:
        return "error", str(errors[0])
    if code or solved != n:
        return "error", f"exit {code}, solved {solved}/{n}"
    if not checked:
        return "unverified", "independent verification missing"
    return "pass", ""


def run_case(name, args, build):
    missing = list(prerequisites(name, args, build["models"]))
    case = dict(name=name, status="skipped", detail=", ".join(missing))
    if missing:
        return case
    start = time.perf_counter()
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "results"
        cmd = command(name, args, output)
        case["argv"] = cmd
        try:
            proc = subprocess.run(cmd, cwd=ROOT, capture_output=True)
            case["exit"] = proc.returncode
            if proc.stderr:
                case["stderr"] = proc.stderr[:1000].decode(errors="replace")
            if name in ("mul4", "mul8"):
                report = product_report(output.read_bytes())
            else:
                report = decode(output.read_bytes() if name == "tia" else proc.stdout)
            status, detail = grade(report, proc.returncode)
            after = subprocess.check_output([args.mirch, "--version", "--json"], timeout=5)
            if decode(after)["sha256"] != build["sha256"]:
                status, detail = "error", "solver changed during the campaign"
            case.update(status=status, detail=detail, report=report)
        except (KeyError, OSError, ValueError, TypeError, OverflowError, WorkerError, subprocess.SubprocessError) as exc:
            case.update(status="error", detail=case.get("stderr") or str(exc))
    case["wall_s"] = time.perf_counter() - start
    return case


def run(parser, args, build):
    names = args.boss or list(RUNNERS)
    if not set(names) <= RUNNERS.keys() or len(set(names)) != len(names):
        parser.error("select unique cases from " + ", ".join(RUNNERS))
    if args.osdi:
        parser.error("use --process for the trusted CMG 107 process directory with --boss")
    if args.jobs is None:
        args.jobs = 1
    if not 1 <= args.jobs <= 128:
        parser.error("--jobs must be between 1 and 128")
    if (args.control or args.method) and not {"mul4", "mul8"}.intersection(names):
        parser.error("--method and --control apply only to mul4 and mul8")
    args.control = args.control or "trial"
    args.mirch = shutil.which(args.mirch) or args.mirch
    args.tl072 = args.tl072 or examples_directory() / "optran/models/TL072.301"
    for key in ("mirch", "ngspice", "process", "tl072"):
        if value := getattr(args, key):
            setattr(args, key, Path(value).absolute())
    cases = []
    if not args.json:
        print("Circuit    Verdict      Solved   Mirch s    Wall s    First problem", flush=True)
    for name in names:
        case = run_case(name, args, build)
        cases.append(case)
        if not args.json:
            count = solver = wall = "-"
            if "report" in case:
                r = case["report"]
                count, solver = f"{r['solved']}/{r['requested']}", f"{r['seconds']:.3f}"
            if "wall_s" in case:
                wall = f"{case['wall_s']:.3f}"
            detail = " ".join(case["detail"].split())[:180]
            print(f"{name:10} {case['status']:10} {count:>8} {solver:>9} {wall:>9}    {detail}".rstrip(),
                  flush=True)
    if args.json:
        print(json.dumps(dict(schema="mirch.boss.v1", build=build, cases=cases), allow_nan=False))
    return int(any(c["status"] != "pass" for c in cases))
