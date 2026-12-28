"""Score fresh Mirch solves against a pinned TL072 model in ngspice 47."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from bench.refpaths import examples_directory, ngspice_executable
from bench.unfamiliar.reference import read_deck, read_wave, spice_input

MODEL = "TL072.301"
DUAL = "TL072-dual.lib"
DUAL_SHA = "f1caceed9a94c9335395dfd9b655996567ec85806be03abba61b2f74bf80ad12"
SHA = "d57b9f93bcbb4bf03794ca35678670c728e3a6fb320a3beaf119cf6fe8f314a6"
# (fixture, load, predicted design acceptance). A failed solve never counts.
CASES = [
    ("follower", "1k", True), ("translate", "1k", True),
    ("pair", "100", True), ("pair", "50", False),
    ("gain", "100p", True), ("gain", "1n", False),
    ("step", "100p", True), ("step", "1n", False),
]
DC = {
    "follower": {"output": "v(out)", "drive": "i(v.xbuf.vlim)"},
    "dual": {"positive": "v(out)", "negative": "v(inv)",
             "source": "i(v.xpackage.v.xu1a.vlim)", "sink": "i(v.xpackage.v.xu1b.vlim)"},
    "translate": {"output": "v(out,ref)", "drive": "i(v.xbuf.vlim)"},
    "pair": {"positive": "v(out)", "negative": "v(inv)",
             "source": "i(v.xsource.vlim)", "sink": "i(v.xsink.vlim)"},
}
DC["cold"] = DC["follower"]
LIMITS = {
    "follower": {"output": 1e-5, "drive": 2.5e-7},
    "translate": {"output": 1e-5, "drive": 2.5e-7},
    "pair": {"positive": 1e-5, "negative": 1e-5, "source": 2.5e-7, "sink": 2.5e-7},
    "gain": {"gain": 1e-4, "phase": .01},
    "step": {"peak": 2e-5, "low": 2e-5, "high": 2e-5},
}
LIMITS["cold"] = LIMITS["follower"]
LIMITS["dual"] = LIMITS["pair"]


def fixture(name, load):
    deck = (HERE / (name + ".cir")).read_text()
    if name in ("pair", "dual"):
        deck = deck.replace("Rload out 0 100", f"Rload out 0 {load}")
        deck = deck.replace("Rsink inv 0 100", f"Rsink inv 0 {load}")
    elif name in ("gain", "step"):
        deck = deck.replace("Cload out 0 100p", f"Cload out 0 {load}")
    return deck


def sweep():
    """Perturb the fixtures independently of the original design decisions."""
    for temp in (-40, 27, 125):
        for resistance in (100, 1000):
            for drive in (-12, -3, -1, 0, 1, 3, 12):
                label = f"{temp}C-{resistance}ohm-{drive}V"
                yield "follower", label, None, None, f"""* Loaded DC follower
.temp {temp}
Vp vp 0 15
Vn vn 0 -15
Vsig inp 0 {drive}
Xbuf inp out vp vn out TL072
Rload out 0 {resistance}
.include {MODEL}
.op
.measure output v(out)
.measure drive i(Xbuf.VLIM)
.end
"""
    for gain in (1, 2, 5, 10, 11, 20, 101):
        # At unity, physically remove the feedback network. The last
        # target demands 25.25 V DC, above the positive supply.
        feedback = "" if gain == 1 else f"Rfb out fb {gain-1}k\nRg fb 0 1k\n"
        for load in ("0", "10p", "100p", "1n"):
            capacitor = "" if load == "0" else f"Cload out 0 {load}\n"
            for frequency in ("1", "1000", "100000", "1meg", "10meg"):
                label = f"{gain}x-{load}F-{frequency}Hz"
                yield "gain", label, None, min(.25 * gain, 12), f"""* Noninverting small-signal response
Vp vp 0 15
Vn vn 0 -15
Vsig inp 0 .25 ac 1
Xbuf inp {'fb' if feedback else 'out'} vp vn out TL072
{feedback}Rload out 0 10k
{capacitor}.include {MODEL}
.ac freq={frequency}
.measure gain v(out) mag
.measure phase v(out) phase
.end
"""


def decision(name, v):
    if name == "cold":
        return abs(v["output"] + 3) <= .001
    if name in ("follower", "translate"):
        return abs(v["output"] - 1) <= .001
    if name in ("pair", "dual"):
        return max(abs(v["positive"] - 2), abs(v["negative"] + 2)) <= .001
    if name == "gain":
        return v["gain"] <= 1.2
    if name == "step":
        return 1.099 <= v["low"] <= v["high"] <= 1.101
    raise ValueError(name)


def compare(name, got, expected, scale=1):
    for key, limit in LIMITS[name].items():
        actual, goal = got[key], expected[key]
        if abs(actual - goal) > limit * scale:
            raise ValueError(f"{key}={actual}, expected {goal} within {limit * scale:g}")


def launch(cmd, cwd):
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=30,
                          env=dict(os.environ, LC_ALL="C", HOME=str(cwd), OMP_NUM_THREADS="1"))
    if proc.returncode:
        raise ValueError(f"exit {proc.returncode} {(proc.stderr or proc.stdout)[:500].strip()}")
    return proc


def run_ngspice(ng, cwd, text):
    (cwd / "reference.cir").write_text(text)
    proc = launch([ng, "-n", "-b", "reference.cir"], cwd)
    log = proc.stdout + proc.stderr
    if ("Using KLU as Direct Linear Solver" not in log or
            re.search(r"(?im)^\s*(error|warning|fatal)|simulation aborted", log)):
        raise ValueError(f"ngspice output: {proc.stderr[:250]} {proc.stdout[-450:]}")
    return proc


def reference(ng, cwd, name, deck, fine, sweep, seed):
    # Keep every electrical card. Only translate the host analysis and probes.
    library = DUAL if name == "dual" else MODEL
    cards, analysis = deck.split(f".include {library}\n")
    options = ".option klu gmin=" + ("1e-16" if fine else "1e-14")
    if sweep:
        # Use source stepping directly if the nominal Newton solve stalls.
        options += " gminsteps=0"
        if seed is not None:
            options += f"\n.nodeset v(out)={seed}"
    if name in DC:
        probes = DC[name]
        text = cards + f""".include {library}
{options} reltol=1e-8 abstol=1e-15 vntol=1e-10
.control
set numdgt=17
op
print {' '.join(probes.values())}
quit
.endc
.end
"""
    else:
        cards, settings, measures = read_deck(cards + analysis)
        cards.extend([f".include {library}", options])
        text, probes = spice_input((cards, settings, measures), "gear", .125 if fine else .25, False)
    proc = run_ngspice(ng, cwd, text)
    if name in DC:
        rows = re.findall(r"^(\S+) = (\S+)$", proc.stdout, re.M)
        if [p for p, _ in rows] != list(probes.values()):
            raise ValueError(f"incomplete DC probes {rows}")
        return dict(zip(probes, (float(value) for _, value in rows)))
    return read_wave(cwd / "wave.dat", "gear", probes, settings, measures)


def candidate(mirch, cwd, deck):
    (cwd / "job.cir").write_text(deck)
    proc = launch([mirch, "job.cir"], cwd)
    data = json.loads(proc.stdout)
    if proc.stderr or data["case"] != "default" or data["solve"] != "ok" or data["status"] != "ok":
        raise ValueError(proc.stderr[:250] or proc.stdout[:250])
    if not isinstance(data["results"], dict):
        raise ValueError("missing measurement map")
    values = {}
    for key, m in data["results"].items():
        unit = "A" if key in ("drive", "source", "sink") else "deg" if key == "phase" else "V"
        if m["unit"] != unit or m["status"] != "ok":
            raise ValueError(f"{key}={m}")
        values[key] = m["value"]
    return values


def import_model(row, name, deck, files):
    """Translate only the candidate library. Leave reference bytes intact."""
    from tools.import_spice import plan
    library = DUAL if name == "dual" else MODEL
    includes = {MODEL: files[MODEL].decode("ascii")} if name == "dual" else {}
    translated = plan(files[library].decode("ascii"), includes=includes).native("LIB")
    row["import_sha256"] = hashlib.sha256(translated.encode()).hexdigest()
    directive = f".include {library}\n"
    if deck.count(directive) != 1:
        raise ValueError(f"expected one include of {library}")
    return deck.replace(directive, translated)


def run_case(row, name, deck, predicted, seed, files, ng, mirch, imported=False):
    row["stage"] = "fixture"
    if seed is not None:
        row["reference_nodeset_V"] = seed
    row.update(predicted_accept=predicted, deck_sha256=hashlib.sha256(deck.encode()).hexdigest())
    # Fresh directories prevent a truncated run reusing the previous trace.
    for label in ["coarse", "fine"] + (["mirch"] if mirch else []):
        row["stage"] = label
        start = time.monotonic()
        with tempfile.TemporaryDirectory() as directory:
            cwd = Path(directory)
            recipe = deck
            if label == "mirch" and imported:
                recipe = import_model(row, name, deck, files)
            else:
                for filename, data in files.items():
                    (cwd / filename).write_bytes(data)
            if label == "mirch":
                values = candidate(mirch, cwd, recipe)
            else:
                values = reference(ng, cwd, name, deck, label == "fine", predicted is None, seed)
        row[label + "_s"] = time.monotonic() - start
        if set(values) != set(LIMITS[name]):
            raise ValueError(f"unexpected measurements {list(values)}")
        for key, value in values.items():
            if type(value) not in (int, float) or not math.isfinite(value):
                raise ValueError(f"invalid {key}={value}")
        row[label] = values
        if predicted is not None:
            row[label + "_accept"] = decision(name, values)
            if row[label + "_accept"] != predicted:
                raise ValueError(f"design acceptance differs from prediction {predicted}")
        if label == "fine":
            compare(name, row["coarse"], values, .2)
        elif label == "mirch":
            row["absolute_error"] = {k: abs(v - row["fine"][k]) for k, v in values.items()}
            compare(name, values, row["fine"])
    row["stage"] = "verified" if mirch else "reference_only"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=examples_directory() / "optran/models" / MODEL)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--dual", action="store_true", help="also test both loads with TL072-dual.lib")
    parser.add_argument("--cold", action="store_true", help="also test negative drive at -40 C")
    parser.add_argument("--sweep", action="store_true", help="also compare 42 DC and 140 AC operating points")
    parser.add_argument("--import-model", action="store_true",
                        help="translate the candidate library with the ngspice migration planner")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    group.add_argument("--reference-only", action="store_true")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.import_model and args.reference_only:
        parser.error("--import-model requires a Mirch candidate")
    cases = CASES.copy()
    pins = {MODEL: (args.model, SHA)}
    if args.dual:
        pins[DUAL] = (args.model.with_name(DUAL), DUAL_SHA)
        cases += [("dual", "100", True), ("dual", "50", False)]
    if args.cold:
        cases.append(("cold", "100", False))
    files = {}
    for filename, (path, digest) in pins.items():
        try:
            files[filename] = path.read_bytes()
        except OSError as error:
            parser.error(f"{error}. See bench/macromodel/README.md")
        if hashlib.sha256(files[filename]).hexdigest() != digest:
            parser.error(f"expected SHA-256 {digest} for {path}")
    ng = ngspice_executable(parser, args.ngspice)
    mirch = None if args.reference_only else args.mirch.resolve()
    report = {"model_sha256": SHA, "limits": LIMITS, "cases": {}}
    if args.import_model:
        report["import_model"] = True
    if args.dual:
        report["dual_sha256"] = DUAL_SHA
    for name, path in (("ngspice", ng), ("mirch", mirch)):
        if path:
            if not path.is_file():
                parser.error(f"missing {path}")
            report[name + "_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    failed = 0
    jobs = [(n, load, predicted, None, fixture(n, load)) for n, load, predicted in cases]
    if args.sweep:
        jobs.extend(sweep())
    for name, load, predicted, seed, deck in jobs:
        key = f"{name}-{load}"
        row = report["cases"][key] = {}
        try:
            run_case(row, name, deck, predicted, seed, files, ng, mirch, args.import_model)
        except (OSError, ValueError, KeyError, TypeError, subprocess.TimeoutExpired) as error:
            failed += 1
            row["error"] = str(error)
            print(f"{key} {row['stage']} {error}", file=sys.stderr)
    for name, path in (("ngspice", ng), ("mirch", mirch)):
        if path and hashlib.sha256(path.read_bytes()).hexdigest() != report[name + "_sha256"]:
            parser.error(f"{path} changed during the run, repeat on a stable build")
    report["peak_child_rss_kib"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(failed != 0)


if __name__ == "__main__":
    sys.exit(main())
