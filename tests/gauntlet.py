"""Shared CLI and numerical checks for the opt-in circuit replays."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

def require(ok, message):
    if not ok:
        raise ValueError(str(message)[:500])


def near(label, value, target, budget):
    require(math.isclose(value, target, rel_tol=0, abs_tol=budget),
            f"{label} got {value}, expected {target} ± {budget}")


class Replay:
    def __init__(self, args, work):
        self.args = args
        self.work = work

    def with_tt(self, path):
        lib = (self.args.asap7 / "process.lib").read_text()
        (self.work / "asap7_tt.inc").write_text(lib.split(".lib TT\n")[1].split(".endl")[0])
        copy = self.work / path.name
        copy.write_bytes(path.read_bytes())
        return copy, "--osdi", self.args.asap7 / "process.osdi"

    def invoke(self, *cmd, raw=False, refusal=None):
        p = subprocess.run([self.args.mirch, *cmd, *([] if raw else ["--json"])],
                           cwd=self.work, text=True, capture_output=True, timeout=self.args.timeout)
        if refusal:
            code, message = refusal
            row = json.loads(p.stdout)
            require(p.returncode > 0 and row["solve"] == "failed" and
                    row["error"]["code"] == code and message in row["error"]["message"], row)
            return code
        require(p.returncode == 0, p.stderr or p.stdout)
        return p.stdout if raw else json.loads(p.stdout)

    def measure(self, deck, *flags):
        row = self.invoke("run", deck, *flags)
        require(row["solve"] == "ok" and row["status"] == "ok", row)
        values = {}
        for name, result in row["results"].items():
            require(result["status"] == "ok", result)
            values[name] = result["value"]
        return values

    def fit(self, path, pins, band, limit):
        n = len(pins)
        ports = [a for pin in pins for a in ("--port", pin+",0,50")]
        data = self.work / f"fixture.s{n}p"
        data.write_text(self.invoke("ports", path, *ports, *band.split(), "--touchstone", raw=True))
        fit = self.invoke("channel", data, "--ohms", *(["50"]*n),
                         "--max-error", limit, "--dc", "extrapolate")
        require(0 <= fit["gain_bound"] <= 1+fit["passivity_tol"], fit["gain_bound"])
        require(1-2e-8 <= fit["gain_scale"] <= 1, fit["gain_scale"])
        for key in ("fit_error", "validation_error"):
            require(0 <= fit[key] < 5e-8, (key, fit[key]))
        return fit


def main(description, check, count, cmg=None):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("mirch", type=Path)
    if cmg is not None:
        parser.add_argument("--asap7", type=Path, help="local public CMG 107 all-corners directory")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=90)
    parser.add_argument("--case", type=int, action="append", choices=range(1, count+1))
    args = parser.parse_args()
    args.mirch = args.mirch.resolve()
    cases = sorted(set(args.case or range(1, count+1)))
    if cmg is not None and args.asap7:
        args.asap7 = args.asap7.resolve()
    elif cmg in cases:
        if args.case:
            parser.error(f"Case {cmg} requires --asap7")
        print(f"Skipping {cmg} without --asap7")
        cases.remove(cmg)

    def replay(i):
        start = time.monotonic()
        try:
            with tempfile.TemporaryDirectory() as tmp:
                result = check(i, Replay(args, Path(tmp)))
        except (ValueError, IndexError, KeyError, TypeError, OSError, subprocess.TimeoutExpired) as exc:
            print(f"{i:02d} FAIL {exc}", flush=True)
            return "failed"
        print(f"{i:02d} {result} {time.monotonic()-start:.2f}s", flush=True)
        return result

    with ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(replay, cases))
    errors = results.count("failed")
    refusals = sum(s.startswith("E_") for s in results)
    label = "refusal" if refusals == 1 else "refusals"
    print(f"{len(results)-errors-refusals} solved or fitted, {refusals} expected {label}, {errors} failed")
    return int(errors != 0)
