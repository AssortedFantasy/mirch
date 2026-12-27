"""Compare lossless T cards in Mirch, ngspice and Xyce against analytic samples."""

import argparse
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.refpaths import reference_bins


@dataclass(frozen=True)
class Measure:
    probe: str
    at_ns: float
    expected: float
    limit: float
    level: float | None = None


def cases():
    """Generate independent problems. Times are ns, voltages V and currents A."""
    def base(load, shift=0):
        return f"""Vdrive d 0 pwl(0 0 {0.5+shift}n 0 {0.6+shift}n 1)
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 {load}
"""

    for shift in (0, .0037):
        for load in (25, 50, 100):
            v = load/(load+50)
            yield f"load-{load}-shift-{shift}", base(load,shift), [
                Measure("v(b)", 2, v, 1e-3),
                Measure("v(a)", 2, .5, 1e-3),
                Measure("v(a)", 3, v, 1e-3),
                Measure("i(Vdrive)", 2, -.01, 20e-6),
                Measure("i(Vdrive)", 3, -1/(load+50), 20e-6),
                Measure("v(b)", 0, (1.55+shift)*1e-9, 1e-12, level=v/2),
            ]
    yield "open-stub", base(50) + "Tstub a 0 s 0 z0=50 td=315p\n", [
        Measure("v(s)", 1, 2/3, 1e-3),
        Measure("v(b)", 1.8, 1/3, 1e-3),
        Measure("v(b)", 2.3, 5/9, 1e-3),
        Measure("v(b)", 3.05, 13/27, 1e-3),
    ]

    # Z0 || Rl = 100/3 ohms. The input ramp lasts 3 time constants.
    def rc(u):
        return (min(u,1) + math.expm1(-3*min(u,1))/3 * math.exp(-3*max(0,u-1))) * 2/3
    yield "loaded", base(100) + "Cload b 0 1p\n", [
        Measure("v(b)", 1.55, rc(.5), 1e-5),
        Measure("v(b)", 1.6, rc(1), 1e-5),
        Measure("v(b)", 1.7, rc(2), 1e-5),
        Measure("v(a)", 2.7, rc(2), 1e-5),
    ]

    lo, hi = 0., 1.
    vt = 1.380649e-23 * 300.15 / 1.602176634e-19
    for _ in range(80):
        v = (lo+hi)/2
        if (1-v)/50 > v/100 + 1e-14*math.expm1(v/vt):
            lo = v
        else:
            hi = v
    yield "diode", base(100) + "D1 b 0 md\n.model md d (is=1e-14 n=1)\n", [
        Measure("v(b)", 2, lo, 1e-5),
        Measure("v(a)", 3, lo, 1e-5),
    ]


def deck(engine, net, requests, step_ps, default_at, stop_ns=4):
    if engine == "mirch":
        text = net + f".tran to={stop_ns}n rtol=1e-5\n"
    else:
        text = "Line comparison\n" + net
        if engine == "xyce":
            text += ".options measure measdgt=16\n.options timeint reltol=1e-6 abstol=1e-12\n"
        else:
            text += ".option reltol=1e-6 abstol=1e-12\n"
        text += f".tran {step_ps}p {stop_ns}n 0 {step_ps}p\n"
    for j, m in enumerate(requests):
        if engine == "mirch":
            op = f"{m.probe} at={m.at_ns}n" if m.level is None else f"{m.probe} rise=1 level={m.level}"
            text += f".measure q{j} {op}\n"
        else:
            op = f"find {m.probe} at={m.at_ns}n" if m.level is None else f"when {m.probe}={m.level} rise=1"
            if engine == "xyce" and m.level is None and not default_at:
                # Its default absolute AT match window spans a full picosecond.
                op += " minval=1e-21"
            text += f".measure tran q{j} {op}\n"
    return text + ".end\n"


def execute(engine, exe, net, requests, step, default_at=False, *, stop_ns=4):
    with TemporaryDirectory() as directory:
        work = Path(directory)
        start = perf_counter_ns()
        text = deck(engine, net, requests, step, default_at, stop_ns)
        (work / "case.cir").write_text(text, encoding="ascii")
        args = [exe] + (["-n", "-b"] if engine == "ngspice" else []) + ["case.cir"]
        proc = subprocess.run(args, cwd=work, timeout=30, text=True, capture_output=True,
                              env=dict(HOME=directory, LC_ALL="C", PATH="/usr/bin:/bin",
                                       NGSPICE_MEAS_PRECISION="16", OMP_NUM_THREADS="1",
                                       OPENBLAS_NUM_THREADS="1"))
        if proc.returncode:
            raise ValueError(f"exit {proc.returncode}\n{proc.stderr[-400:]}\n{proc.stdout[-400:]}")
        method = engine
        if engine == "mirch":
            result = json.loads(proc.stdout)
            method = result["stats"]["method"]
            values = [result["results"][f"q{j}"]["value"] for j in range(len(requests))]
        else:
            output = (work/"case.cir.mt0").read_text() if engine == "xyce" else proc.stdout
            matches = re.findall(r"^\s*q(\d+)\s*=\s*(\S+)", output, re.I|re.M)
            if len(matches) != len(requests):
                raise ValueError(f"expected {len(requests)} measurements, found {matches}")
            answers = dict(matches)
            values = [float(answers[str(j)]) for j in range(len(requests))]
        elapsed = perf_counter_ns()-start
    if not all(math.isfinite(v) for v in values):
        raise ValueError(f"nonfinite result {values}")
    return dict(values=values, elapsed_ns=elapsed, method=method,
                input_sha256=hashlib.sha256(text.encode("ascii")).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--bin", type=Path, help="override the reference bin directory (see docs/references.md)")
    parser.add_argument("--step", type=float, default=1, help="reference maximum step in ps")
    parser.add_argument("--xyce-default-at", action="store_true", help="replay the broad default AT window")
    parser.add_argument("--output", type=Path, help="optional full JSONL results")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    if not math.isfinite(args.step) or args.step <= 0:
        parser.error("step must be positive")
    engines = dict(mirch=args.mirch, **reference_bins(parser, ("ngspice", "xyce"), args.bin, flag="--bin"))
    records = []
    failures = 0
    for case, net, requests in cases():
        for engine, exe in engines.items():
            entry = dict(case=case, engine=engine, requests=[vars(m) for m in requests],
                         step_ps=None if engine == "mirch" else args.step)
            try:
                entry.update(execute(engine, exe.absolute(), net, requests, args.step, args.xyce_default_at))
                errors = [abs(v-m.expected) for m,v in zip(requests,entry["values"])]
                entry["errors"] = errors
                ratio = max(err/m.limit for err,m in zip(errors,requests))
                if args.show:
                    print(f"{case:24} {engine:8} worst normalized error {ratio:.5g}")
                for m,v,err in zip(requests,entry["values"],errors):
                    if err > m.limit:
                        raise ValueError(f"{m} observed {v:.17g}, error {err:.5g}")
                entry["status"] = "ok"
            except (KeyError,ValueError,OSError,subprocess.SubprocessError) as exc:
                failures += 1
                entry.update(status="failed", error=str(exc))
                print(f"{case} {engine}: {exc}", file=sys.stderr)
            records.append(entry)
    if args.output:
        args.output.write_text("".join(json.dumps(r,allow_nan=False)+"\n" for r in records))
    if failures:
        print(f"{failures} failures. Replay with {' '.join(sys.orig_argv)}", file=sys.stderr)
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
