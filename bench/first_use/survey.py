"""Measure first contact with unedited ngspice examples. Never execute their controls."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import examples_directory

EXTENSIONS = {".sp", ".cir", ".net", ".deck", ".spi"}
ANALYSES = {"ac", "dc", "tran", "op", "noise", "sp", "sens", "tf", "pz", "pss", "disto"}


def inventory(data):
    """Lexical signals only. Includes, branches and continuation lines are not expanded."""
    deck, control, props = set(), set(), set()
    inside = False
    for line in data.decode("utf-8", "replace").splitlines()[1:]:
        line = line.strip().lower()
        if not line or line.startswith("*"):
            continue
        key = line.split()[0]
        if key == ".control":
            inside = True
        elif key == ".endc":
            inside = False
        elif inside:
            control.add(key)
        else:
            deck.add(key)
            if key.startswith("+"):
                props.add("continuation")
            if re.search(r"\bpoly\s*\(", line):
                props.add("poly")
            if key == ".model" and len(line.split()) >= 3:
                family = line.split()[2].split("(")[0]
                if family in {"nmos", "pmos", "npn", "pnp", "vdmos", "d", "sw"}:
                    props.add("model_" + family)
            if re.search(r"\bthermal\b", line):
                props.add("thermal")
    for key in (".model", ".subckt", ".include", ".param", ".lib"):
        if key in deck:
            props.add(key)
    for analysis in ANALYSES:
        if "." + analysis in deck or analysis in control:
            props.add("request_" + analysis)
    for feature in ("meas", "measure", "probe", "four", "fft"):
        if "." + feature in deck or feature in control:
            props.add("request_" + ("meas" if feature == "measure" else feature))
    if deck & {".step"} or control & {"alter", "alterparam", "altermod", "while", "foreach", "dowhile", "repeat"}:
        props.add("possible_variation")
    return sorted(props)


def check(binary, path):
    try:
        proc = subprocess.run([binary, "--legacy", "--check", path], stdin=subprocess.DEVNULL,
                              capture_output=True, text=True, errors="replace", timeout=5)
    except subprocess.TimeoutExpired:
        return "timeout"
    if proc.returncode == 0:
        return "accepted"
    if proc.returncode < 0:
        return f"signal_{-proc.returncode}"
    code = re.search(r"\b(E_\w+)\b", proc.stderr)
    if not code:
        return "unclassified_error"
    directive = re.search(r"unsupported directive (\.\w+)", proc.stderr)
    return code[1]+(" "+directive[1].lower() if directive else "")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def survey(root, binary):
    if not root.is_dir():
        raise ValueError(f"examples directory missing at {root}. See docs/references.md")
    before = digest(binary) if binary else None
    rows = []
    manifest = hashlib.sha256()
    for path in sorted(root.rglob("*")):
        if path.suffix.lower() not in EXTENSIONS or not path.is_file():
            continue
        name = path.relative_to(root).as_posix()
        data = path.read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        manifest.update(f"{sha}  {name}\n".encode())
        row = dict(name=name, sha256=sha, features=inventory(data))
        if binary:
            row["check"] = check(binary, path)
        rows.append(row)
    if not rows:
        raise ValueError("no candidates")
    if binary and before != digest(binary):
        raise ValueError("binary changed during the survey, repeat against a stable build")
    totals = dict(count=len(rows), directories=len({r["name"].split("/")[0] for r in rows}),
                  manifest_sha256=manifest.hexdigest(), binary_sha256=before,
                  features=Counter(k for r in rows for k in r["features"]))
    if binary:
        totals["check"] = Counter(r["check"] for r in rows)
    return {"summary": totals, "files": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("examples", type=Path, nargs="?",
                        default=examples_directory(), help="ngspice examples tree (see docs/references.md)")
    parser.add_argument("--check", type=Path, metavar="MIRCH",
                        help="also parse the unedited files using a local binary and --legacy --check")
    parser.add_argument("--details", type=Path, help="save per-file hashes, statuses and signals")
    args = parser.parse_args()
    try:
        result = survey(args.examples.resolve(), args.check.resolve() if args.check else None)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    if args.details:
        args.details.parent.mkdir(parents=True, exist_ok=True)
        args.details.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result["summary"], sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
