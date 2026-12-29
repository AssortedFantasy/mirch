"""Check design decisions on public fixtures. Run from the repository root."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import cmath
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

from reference import read_deck, read_wave, spice_input

HERE = Path(__file__).resolve().parent
# A design that violates a spec is an expected negative control, not a solver error.
EXPECTED = {
    "ota_base": False, "ota_fast_bias": True, "ota_large_cc": False,
    "strongarm_asym": False, "strongarm_bal_cap": True, "strongarm_sym": True,
    "sc_bare": False, "sc_dummy": False, "sc_dummy_tuned": True,
    "pdn_low_esr_single_edge": True, "pdn_low_esr_prbs": False, "pdn_damped_prbs": True,
    "fabric_coupled": False, "fabric_shielded": True,
}
# Rounded controls from external replays. PDN AC has a separate analytic oracle.
CONTROLS = {
    "pdn_ac": {},
    "ota_ac": {"loop_mag": (16.3733, 1e-3), "loop_phase": (89.5961, 1e-3)},
    "repro_posfb_newton": {"v_end": (0, 1e-6)},
    "repro_dummy_2p3u": {"v_hold_6n": (.61053, 5e-5)},
    "repro_series_rail": {"p0_end": (0, 1e-6)},
}


def pdn_impedance():
    # AC short at the VRM. The reverse-biased clamp has negligible conductance.
    s = 2j * math.pi * 265.26e6
    pcb = 1 / (1 / .02 + s * 20e-9 + 1 / (.08 + 1 / (s * 5e-9)))
    rail = pcb + .10 + s * (2 * 1.5e-9 - 2 * .6e-9)
    return 1 / (1 / rail + 1 / (.05 + 1 / (s * 200e-12)) + 1 / 2000)


def check_result(name, values):
    absent = {k for k, v in values.items() if v is None}
    if absent != ({"t_899"} if name == "ota_large_cc" else set()):
        raise ValueError(f"unexpected crossing status, absent {sorted(absent)}")
    if any(not math.isfinite(v) for v in values.values() if v is not None):
        raise ValueError("nonfinite measurement")
    if name == "pdn_ac":
        z = pdn_impedance()
        if (abs(values["zpdn_mag"] - abs(z)) > 1e-7 or
                abs(values["zpdn_phase"] - math.degrees(cmath.phase(z))) > 1e-7):
            raise ValueError(f"PDN impedance disagrees with passive reduction {z}")
    if name in CONTROLS:
        for key, (target, tol) in CONTROLS[name].items():
            if abs(values[key] - target) > tol:
                raise ValueError(f"{key}={values[key]} outside {target} +/- {tol}")
        return None
    if name.startswith("ota_"):
        return values["t_901"] <= 25.2e-9
    if name.startswith("strongarm_"):
        if abs(values["vout_diff"]) <= .4:
            raise ValueError("comparator unresolved at 450 ps")
        return values["vout_diff"] > .4
    if name.startswith("sc_"):
        return values["read_min"] >= .595 and values["read_max"] <= .605
    if name.startswith("pdn_"):
        return values["vrail_min"] >= 1.08 and values["vrail_max"] <= 1.32
    if name.startswith("fabric_"):
        return values["v_vic1_pk"] <= .16 and values["v_vic5_min"] >= .64
    raise ValueError(f"unknown case {name}")


def read_mirch(proc, measures, row):
    report = json.loads(proc.stdout)
    row.update(solve=report["solve"], status=report["status"], stats=report.get("stats"))
    if report["solve"] != "ok":
        error = report["error"]
        raise ValueError(f"{error['code']} {error['message']}")
    results = report["results"]
    if set(results) != set(measures):
        raise ValueError(f"unexpected measurements {list(results)}")
    values = {}
    for name, m in results.items():
        if m["status"] == "no_crossing_in_window":
            values[name] = None
        elif m["status"] == "ok" and m["value"] is not None:
            values[name] = m["value"]
        else:
            raise ValueError(f"{name} {m}")
    row["units"] = {name: m["unit"] for name, m in results.items()}
    missing = None in values.values()
    if proc.returncode != int(missing) or report["status"] != ("incomplete" if missing else "ok"):
        raise ValueError("inconsistent Mirch exit or measurement status")
    return values


def launch(cmd, root, row, timeout):
    timer = Path("/usr/bin/time")
    if sys.platform.startswith("linux") and timer.exists():
        cmd = [timer, "-f", "%M", "-o", "rss", *cmd]
    with subprocess.Popen(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, start_new_session=True) as child:
        try:
            out, err = child.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(child.pid, signal.SIGKILL)
            child.communicate()
            raise ValueError(f"timeout after {timeout:g} s") from None
    if sys.platform.startswith("linux") and timer.exists():
        last = (root / "rss").read_text().splitlines()
        if last and last[-1].isdigit():
            row["rss_kib"] = int(last[-1])
    row["rc"] = child.returncode
    return subprocess.CompletedProcess(cmd, child.returncode, out, err)


def evaluate(path, engine, args):
    start = time.perf_counter()
    row = {}
    proc = None
    try:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            text = path.read_text()
            deck = read_deck(text)
            _, settings, measures = deck
            cmg = "level=111" in text
            if engine == "mirch":
                cmd = [args.mirch, "run", path, "--json"]
                if cmg and args.osdi:
                    cmd += ["--osdi", args.osdi]
                proc = launch(cmd, root, row, args.timeout)
                values = read_mirch(proc, measures, row)
            else:
                xyce = engine == "xyce"
                if cmg and not xyce:
                    if not args.osdi or not args.osdi.is_file():
                        raise ValueError("ngspice needs --osdi for BSIM-CMG")
                    (root / "model.osdi").symlink_to(args.osdi)
                data, probes = spice_input(deck, engine, args.step_scale, path.stem.startswith("fabric_"))
                (root / "deck.cir").write_text(data)
                cmd = [args.xyce] if xyce else [args.ngspice, "-n", "-b"]
                proc = launch([*cmd, "deck.cir"], root, row, args.timeout)
                filename = "wave.dat"
                if xyce:
                    filename = "deck.cir.FD.csv" if "freq" in settings else "deck.cir.csv"
                values = read_wave(root / filename, engine, probes, settings, measures)
                if proc.returncode:
                    raise ValueError(f"solver exit {proc.returncode}")
            row["meets_spec"] = check_result(path.stem, values)
            row["results"] = values
            if row["meets_spec"] != EXPECTED.get(path.stem):
                raise ValueError(f"expected meets_spec={EXPECTED[path.stem]}")
    except (OSError, ValueError, KeyError, TypeError) as e:
        row["error"] = str(e)
        if proc and "solve" not in row:
            row["diagnostic"] = (proc.stderr or proc.stdout)[-500:].strip()
    row["wall_s"] = time.perf_counter() - start
    return row


def compare(a, b):
    """Audit absolute differences for each completed pair, in native SI or degrees."""
    return {name: abs(x - b[name]) for name, x in a.items() if x is not None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for tool in ("mirch", "osdi", "ngspice", "xyce"):
        parser.add_argument("--" + tool, type=lambda p: Path(p).resolve())
    parser.add_argument("--jobs", type=int, default=1, help="concurrent decks (default 1 for timing)")
    parser.add_argument("--out", type=Path, help="full precision JSON")
    parser.add_argument("--only", nargs="+", help="substrings of public fixture paths")
    parser.add_argument("--ng-method", choices=["gear", "trap", "both"], default="both")
    parser.add_argument("--step-scale", type=float, default=.5, help="reference maxstep multiplier")
    parser.add_argument("--timeout", type=float, default=300, help="seconds per solver invocation (default 300)")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if not (args.mirch or args.ngspice or args.xyce):
        parser.error("supply at least one of --mirch, --ngspice or --xyce")
    if any(x <= 0 or not math.isfinite(x) for x in (args.step_scale, args.timeout)):
        parser.error("--timeout and --step-scale must be finite and positive")
    paths = sorted(p for p in HERE.glob("*/*.cir") if p.stem in EXPECTED or p.stem in CONTROLS)
    names = EXPECTED.keys() | CONTROLS.keys()
    if len(paths) != len(names) or {p.stem for p in paths} != names:
        parser.error("missing or duplicate public fixture")
    if args.only:
        for token in args.only:
            if not any(token in str(p.relative_to(HERE)) for p in paths):
                parser.error(f"no fixture matches {token!r}")
        paths = [p for p in paths if any(t in str(p.relative_to(HERE)) for t in args.only)]
    def run_deck(path):
        engines = []
        if args.mirch:
            engines.append("mirch")
        if args.ngspice:
            if path.stem.endswith("_ac"):
                engines.append("ngspice")
            elif args.ng_method == "both":
                engines.extend(["gear", "trap"])
            else:
                engines.append(args.ng_method)
        if args.xyce:
            engines.append("xyce")
        rows = {}
        for engine in engines:
            row = evaluate(path, engine, args)
            rows[engine] = row
            if "error" in row:
                detail = row.get("diagnostic", "").splitlines()
                print(path.name, engine, row["error"], *detail[:1], file=sys.stderr, flush=True)
            elif engine != "mirch" and "mirch" in rows and "error" not in rows["mirch"]:
                row["abs_diff_from_mirch"] = compare(rows["mirch"]["results"], row["results"])
        return dict(deck=str(path.relative_to(HERE)), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                    engines=rows)

    with ThreadPoolExecutor(max_workers=min(args.jobs, len(paths))) as pool:
        records = list(pool.map(run_deck, paths))
    failed = any("error" in row for r in records for row in r["engines"].values())
    if args.out:
        report = dict(step_scale=args.step_scale, jobs=args.jobs, cases=records)
        if args.mirch and args.mirch.is_file():
            report["mirch_sha256"] = hashlib.sha256(args.mirch.read_bytes()).hexdigest()
        if args.osdi and args.osdi.is_file():
            report["osdi_sha256"] = hashlib.sha256(args.osdi.read_bytes()).hexdigest()
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
