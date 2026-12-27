"""Replay worst-case eye witnesses on Mirch and optional reference engines."""

import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.line.check import Measure, execute
from bench.refpaths import reference_bins
from lab.channel.eye import deck, read, solve


def cases(args):
    root = Path(__file__).resolve().parents[2]/"lab/channel"
    if args.stubs:
        for name, edits in [("stubs", []), ("retuned", ["Rc.r=50"]), ("early", ["Ta.td=249p"])]:
            spec = read(root/"stubs.json", circuit=root/"stubs.cir", mirch=args.mirch, edits=edits)
            yield name, dict(spec, tolerance=Q("1e-5"))
        return
    pair = root/"pair.json"
    yield "shared", read(pair)
    yield "independent", read(pair, independent=True)
    fast = read(pair, ramp=Q(".05"))
    yield "fast", dict(fast, aperture=[Q(".85"), Q("1.30")], jitter=Q(".05"))


def ns(time):
    return float(time[:-1]) if time.endswith("n") else float(time)*1e9


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--stubs", action="store_true", help="replay the inspected multi-drop bus")
    parser.add_argument("--refs", type=Path, help="also run ngspice-47 and Xyce-7.10.0 from DIR")
    parser.add_argument("--step", type=float, default=.5, help="reference maximum step in ps")
    parser.add_argument("--minbreak", type=float, help="ngspice minimum breakpoint spacing in fs")
    parser.add_argument("--output", type=Path, help="save one JSON record per replay")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    if not math.isfinite(args.step) or args.step <= 0:
        parser.error("require a positive reference step in ps")
    if args.minbreak is not None and (not math.isfinite(args.minbreak) or args.minbreak <= 0
                                      or not args.refs):
        parser.error("--minbreak requires --refs and a positive spacing in fs")
    engines = {"mirch": args.mirch.absolute()}
    if args.refs:
        engines.update(reference_bins(parser, ["ngspice", "xyce"], args.refs))
    rows = []
    for name, spec in cases(args):
        answer = solve(**spec)
        for side in ("low", "high"):
            text = deck(spec["lanes"], answer, side, spec.get("network"))
            net, tail = text.split(".tran to=")
            stop, _, _, probe, when = tail.split()
            sample_ns = ns(when.removeprefix("at="))
            target = float(answer[side]["witness_V"])
            for engine, exe in engines.items():
                limit = 1e-10 if engine == "mirch" else 1e-3
                request = Measure(probe, sample_ns, target, limit)
                row = dict(case=name, side=side, engine=engine, request=vars(request),
                           step_ps=None if engine == "mirch" else args.step, status="failed")
                rows.append(row)
                network = net
                if engine == "ngspice" and args.minbreak:
                    row["minbreak_fs"] = args.minbreak
                    network += f".option minbreak={args.minbreak}f\n"
                try:
                    row.update(execute(engine, exe, network, [request], args.step, stop_ns=ns(stop)))
                    error = row["values"][0]-target
                    row["error_V"] = error
                    if abs(error) > limit:
                        raise ValueError(f"error {error:.9g} V exceeds {limit:g} V")
                    row["status"] = "ok"
                    if args.show:
                        print(name, side, engine, f"{error:.6g} V")
                except (OSError, ValueError, subprocess.SubprocessError) as exc:
                    row["problem"] = str(exc)
                    print(name, side, engine, str(exc), file=sys.stderr)
    if args.output:
        args.output.write_text("".join(json.dumps(r, allow_nan=False)+"\n" for r in rows))
    failed = sum(row["status"] != "ok" for row in rows)
    if failed:
        print(f"{failed} failed. Replay with {' '.join(sys.orig_argv)}", file=sys.stderr)
    return int(bool(failed))


if __name__ == "__main__":
    sys.exit(main())
