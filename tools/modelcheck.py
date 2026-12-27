"""Replay optional public model comparisons on a trusted Linux checkout, offline."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import signal
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
if not __package__:
    sys.path.insert(0, str(ROOT))
from bench.asap7 import cards
from bench.refpaths import NAMES
from models.osdi.build107 import MODULE
from tools.models import GENERIC_CMG


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def identify(name, path):
    info = dict(path=str(path), status="missing")
    if not path.exists():
        return info
    try:
        if name in ("sky130", "asap7"):
            if not path.is_dir():
                raise ValueError("expected a kit cache directory")
            # Each suite verifies the cached files before using them.
            if name == "asap7":
                info.update(revision=cards.REVISION, expected=cards.DIGESTS)
            else:
                info["manifest_sha256"] = digest(ROOT / "bench/pdk/files.sha256")
        else:
            info["sha256"] = digest(path)
            if name in ("cmg107", "cmg111"):
                if info["sha256"] != (MODULE if name == "cmg107" else GENERIC_CMG):
                    raise ValueError("wrong module digest")
            else:
                flags = ["--version", "--json"] if name == "mirch" else ["-v"]
                with tempfile.TemporaryDirectory() as tmp:
                    text = subprocess.check_output(
                        [path, *flags], stderr=subprocess.STDOUT, timeout=15, text=True,
                        cwd=tmp, env=dict(os.environ, HOME=tmp, LC_ALL="C"))
                info["version"] = text.strip()
                if name == "mirch":
                    v = json.loads(text)
                    if (v["sha256"] != info["sha256"] or
                            not all(v["models"][k] for k in ("bsim4", "osdi"))):
                        raise ValueError("expected the mixed solver binary, not its launcher")
                    info["version"] = v
                if name == "ngspice" and not (re.search(r"\bngspice-47(?=\s|:|$)", text)
                                              and "Compiled with KLU Direct Linear Solver" in text):
                    raise ValueError("expected ngspice 47 with KLU")
                if name == "xyce" and not re.search(r"\bXyce Release 7\.10\.0(?=-|\s|$)", text):
                    raise ValueError("expected Xyce 7.10.0")
        info["status"] = "ready"
    except (OSError, ValueError, KeyError, TypeError, subprocess.SubprocessError) as exc:
        info.update(status="invalid", error=str(exc))
    return info


def suites(p, out):
    m, c, n, x = (p[k] for k in ("mirch", "cmg111", "ngspice", "xyce"))
    # Dependencies come from the paths in each replay command.
    return {
        "bsim4": ["models/bsim4/circuits.py", m, n, "--report"],
        "mixed": ["models/mixed/check.py", m, c, n, "--report"],
        "cmg": ["models/osdi/check.py", m, c, n, x, "--report"],
        "gradients": ["tests/gradients/compact.py", m, c, "--ngspice", n, "--report"],
        "startup": ["tests/prebias/compact.py", m, c, n, "--report"],
        "sky130": ["bench/pdk/check.py", p["sky130"], "--ngspice", n, "--mirch", m,
                   "--suite", "anchor", "--report", out / "sky130.jsonl"],
        "asap7": ["bench/asap7/check.py", p["asap7"], m, p["cmg107"], n, x, "--stress", "--report"],
        "audit": ["bench/verify/audit.py", "all", "--candidate", m, "--osdi", c,
                  "--ngspice", n, "--xyce", x, "--moving-cap", "--sat-inductor",
                  "--repeats", "3", "--report", out / "audit.json"],
    }


def evidence(name, out):
    if name == "audit":
        data = json.loads((out / "audit.json").read_text())
        if not data["passed"] or data["skipped"] or data["unmet"]:
            raise ValueError("incomplete or failed audit")
        return {k: data["audit"][k]["pareto_frontier"] for k in ("rc_filter", "mixed_buffer")}
    if name == "asap7":
        rows = [json.loads(line) for line in (out / "asap7.log").read_text().splitlines()
                if line.startswith("{")]
        dc = [r for r in rows if "dc" in r]
        tran = [r["fine"] for r in rows if "tran" in r]
        if len(dc) != 27 or len(tran) != 26:
            raise ValueError("incomplete ASAP7 comparisons")
        return dict(dc_currents=sum(len(r["mirch"]) for r in dc), transients=len(tran),
                    worst_crossing_difference_s={
                        ref: max(abs(r["mirch"][edge] - r[ref][edge])
                                 for r in tran for edge in ("rise", "fall"))
                        for ref in ("ngspice", "xyce")})
    if name == "sky130":
        data = json.loads((out / "sky130.jsonl").read_text().splitlines()[-1])
        if data["count"] != 6 or data["compared"] != 6 or data["failures"]:
            raise ValueError("incomplete or failed SKY130 comparisons")
        return data
    return {}


def run(name, argv, out, timeout):
    start = time.monotonic()
    row = dict(argv=list(map(str, argv)), log=name + ".log", status="failed")
    try:
        with (out / row["log"]).open("w") as log:
            with subprocess.Popen(argv, cwd=ROOT, start_new_session=True, stdout=log,
                                  stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONOPTIMIZE="")) as proc:
                try:
                    row["exit"] = proc.wait(timeout=timeout)
                except (subprocess.TimeoutExpired, KeyboardInterrupt):
                    os.killpg(proc.pid, signal.SIGKILL)
                    raise
        if row["exit"] == 0:
            row.update(measurements=evidence(name, out), status="passed")
    except (ValueError, OSError, KeyError, IndexError, TypeError, subprocess.TimeoutExpired) as exc:
        row["error"] = str(exc)
    row["seconds"] = time.monotonic() - start
    return row


def check_unchanged(inputs):
    for name, item in inputs.items():
        if "sha256" not in item or item["status"] != "ready":
            continue
        try:
            current = digest(Path(item["path"]))
            if current == item["sha256"]:
                continue
            item["sha256_after"] = current
            error = f"changed during run, SHA-256 {item['sha256']} -> {current}"
        except OSError as exc:
            error = str(exc)
        item.update(status="invalid", error=error)
        print(name, item["path"], error, file=sys.stderr)


def verdict(inputs, results):
    if any(i["status"] == "invalid" for i in inputs.values()) or any(
            r["status"] == "failed" for r in results.values()):
        return "failed", 1
    if not results or any(r["status"] != "passed" for r in results.values()):
        return "incomplete", 2
    return "passed", 0


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def main():
    now = datetime.now(timezone.utc)
    parser = argparse.ArgumentParser(description=__doc__)
    defaults = dict(mirch="out/models/bin/solver", cmg111="out/models/bsimcmg.osdi",
                    cmg107="out/fins/process.osdi", sky130="out/sky130", asap7="out/asap7",
                    refs="out/references/bin", out=now.strftime("out/modelcheck/%Y%m%dT%H%M%S.%fZ"))
    for name, path in defaults.items():
        parser.add_argument("--" + name, type=Path, default=path, help=f"default {path}")
    parser.add_argument("--timeout", type=int, default=600, help="seconds per suite")
    args = parser.parse_args()
    if args.timeout < 1:
        parser.error("timeout must be positive")
    out = args.out.absolute()
    try:
        out.mkdir(parents=True, exist_ok=False)
    except OSError as exc:
        parser.error(str(exc))
    print(out, flush=True)
    paths = {k: getattr(args, k).absolute() for k in defaults if k not in ("refs", "out")}
    paths.update({k: args.refs.absolute() / v for k, v in NAMES.items()})
    inputs = {k: identify(k, v) for k, v in paths.items()}
    for key, info in inputs.items():
        if info["status"] != "ready":
            print(key, info["status"], info["path"], info.get("error", ""), file=sys.stderr)
    rows = {}
    report = dict(started=now.isoformat(), harness=git("rev-parse", "HEAD"),
                  dirty=bool(git("status", "--porcelain")), python=platform.python_version(),
                  platform=platform.platform(), inputs=inputs, suites=rows, timeout=args.timeout,
                  status="running")

    def save():
        tmp = out / "report.tmp"
        tmp.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        tmp.replace(out / "report.json")

    save()
    for name, cmd in suites(paths, out).items():
        blocked = [k for k, v in paths.items() if v in cmd and inputs[k]["status"] != "ready"]
        rows[name] = (dict(status="blocked", inputs=blocked) if blocked else
                      run(name, [sys.executable, *cmd], out, args.timeout))
        save()
        row = rows[name]
        detail = ", ".join(blocked) if blocked else f"{row['seconds']:.2f}s  {row['log']}"
        print(name, row["status"], detail, flush=True)
    check_unchanged(inputs)
    report["status"], code = verdict(inputs, rows)
    save()
    print(report["status"], out / "report.json")
    return code


if __name__ == "__main__":
    sys.exit(main())
