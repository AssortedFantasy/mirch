"""Measure fresh command-line runs at the same IF and spur error budgets.

Run from the project root. Each JSON line includes full-precision peak phasors,
time through consumption, and optionally GNU time child peak RSS in KiB.
"""

import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

from reference import mixer, switch

HERE = Path(__file__).parent


def inputs(case):
    rf = 100.01e6 if case.startswith("near") else 101e6
    gain = 0 if case == "product" else 16
    load = 2000 if case == "sweep" else 1000
    shunt = "Redit out 0 2k\n" if case == "edit" else ""
    return rf, gain, load, shunt


def truth(case):
    rf, gain, load, shunt = inputs(case)
    if case == "near-switch":
        return switch(samples=4000000, cycles=2, near=True)[1:3]
    if case == "switch":
        return switch(samples=160000)[1:3]
    raw = mixer(gain, rf, 65536)
    frequencies = (rf-100e6, 300e6-rf)
    return [v*(1+1j*f/1e6)/(1+(load/2000 if shunt else 0)+1j*f/1e6*load/1000)
            for v, f in zip(raw, frequencies)]


def source(case, sim, settings):
    rf, gain, load, shunt = inputs(case)
    if sim == "mirch":
        name = "switch" if case.endswith("switch") else "mixer"
        deck = (HERE / f"{name}.cir").read_text()
        deck = deck.replace("101Meg", str(rf)).replace("-60 16)", f"-60 {gain})")
        deck = deck.replace("1k\nC1", f"{load}\n{shunt}C1")
        h, g, tol = settings
        return re.sub(r"harmonics=\d+ (.*)harmonics2=\d+",
                      rf"harmonics={h} \g<1>harmonics2={g} rtol={tol}", deck)
    deck = f"* Time-origin calibration by RF and LO probes\nVrf rf 0 sin(0 .01 {rf} 0 0 120)\n"
    if case.endswith("switch"):
        deck += """Vlo lo 0 sin(.45 .4 100Meg 0 0 30)
M1 rf lo out 0 nsw w=10u l=1u
.model nsw nmos (level=1 vto=0.45 kp=500u lambda=0.04 is=1e-30)
R1 out 0 1000
"""
    else:
        osc = "tanh(16*V(lo))" if gain else "V(lo)"
        deck += f"Vlo lo 0 sin(0 1 100Meg 0 0 30)\nB1 in 0 V={{V(rf)*{osc}}}\nR1 in out {load}\n"
    deck += shunt+"C1 out 0 159.15494309189535p\n"
    if sim == "xyce":
        h, g = settings
        return deck + f""".hb 100Meg {rf}
.options hbint numfreq={h},{g} selectharms=box tahb=0
.print hb_fd format=csv precision=16 vr(out) vi(out) vr(rf) vi(rf) vr(lo) vi(lo)
.end
"""
    # Store one coherent period on an interpolated output grid after
    # at least 18 passive RC time constants, including the load edits.
    start = 6 if load == 2000 else 3
    step, output = settings
    length = 100 if case.startswith("near") else 1
    return deck + f""".option interp reltol=1e-6 vntol=1e-10 abstol=1e-14
.control
set numdgt=16
tran {output}p {start+length}u {start}u {step}p
let count = length(time)
let re1 = 2*mean(v(out)*cos(2*pi*{rf-100e6}*time))
let im1 = -2*mean(v(out)*sin(2*pi*{rf-100e6}*time))
let re2 = 2*mean(v(out)*cos(2*pi*{300e6-rf}*time))
let im2 = -2*mean(v(out)*sin(2*pi*{300e6-rf}*time))
print count re1 im1 re2 im2
quit
.endc
.end
"""


def consume(case, sim, settings, directory, stdout):
    if sim == "mirch":
        data = json.loads(stdout)
        if data["status"] != "ok":
            raise ValueError(stdout)
        y = data["results"]
        return [complex(y[k+"_real"]["value"], y[k+"_imag"]["value"]) for k in ("if", "spur")]
    if sim == "ngspice":
        y = {k: float(v) for k, v in re.findall(r"(?m)^(count|re[12]|im[12]) = (\S+)", stdout)}
        count = (100 if case.startswith("near") else 1)*1e6/settings[1]
        if y["count"] != count:
            raise ValueError(f"expected {count} coherent samples, got {y['count']}")
        return [complex(y["re1"], y["im1"]), complex(y["re2"], y["im2"])]
    with (directory / "input.cir.HB.FD.csv").open() as f:
        rows = {float(r["FREQ"]): r for r in csv.DictReader(f)}
    rf = inputs(case)[0]

    def value(f, probe="OUT"):
        # Xyce prints two-sided coefficients. Confirm both scaling and
        # time origin against a known independent source before scoring.
        row = rows[f]
        return 2*complex(float(row[f"VR({probe})"]), float(row[f"VI({probe})"]))

    if abs(value(rf, "RF")-complex(0.008660254037844386, .005)) > 1e-8:
        raise ValueError("incorrect RF reference")
    return [value(rf-100e6), value(300e6-rf)]


def compare(exe, case, sim, settings, expected, rss):
    record = dict(case=case, engine=sim, settings=settings, passed=False)
    started = time.perf_counter()
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        (directory / "input.cir").write_text(source(case, sim, settings))
        command = [exe] + (["-b"] if sim == "ngspice" else []) + ["input.cir"]
        if rss:
            # Python's high-water mark prior to exec can dominate wait4.
            # Run separate memory trials from a small launcher.
            command = ["/usr/bin/time", "-o", "memory.txt", "-f", "%M"] + command
        with tempfile.TemporaryFile(mode="w+") as output:
            proc = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT, cwd=tmp)
            output.seek(0)
            log = output.read()
        if rss:
            record["child_kib"] = int((directory / "memory.txt").read_text().splitlines()[-1])
        try:
            if proc.returncode:
                raise ValueError(f"exit {proc.returncode}")
            result = consume(case, sim, settings, directory, log)
            errors = [abs(y-v) for y, v in zip(result, expected)]
            score = max(errors[0]/1e-6, errors[1]/1e-7)
            record.update(peak_V=[[y.real, y.imag] for y in result], error_V=errors,
                          target_V=[[y.real, y.imag] for y in expected], score=score, passed=score < 1)
        except (KeyError, ValueError, FileNotFoundError) as exc:
            record.update(failure=str(exc)[:400], log_tail=log[-400:])
    record["wall_s"] = time.perf_counter()-started
    return record


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    p.add_argument("--ngspice", type=Path)
    p.add_argument("--xyce", type=Path)
    p.add_argument("--cases", nargs="+", choices="mixer switch product near near-switch sweep edit".split(),
                   default=["mixer", "switch"])
    p.add_argument("--repeat", type=int, default=1)
    p.add_argument("--refine", action="store_true")
    p.add_argument("--rss", action="store_true", help="Include GNU time in the command for memory trials")
    args = p.parse_args()
    if args.repeat < 1:
        p.error("--repeat must be positive")
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    failed = False
    for case in args.cases:
        expected = truth(case)
        settings = {"mirch": [(5, 1, .001), (7, 2, 1e-5)] if case.endswith("switch") else [(5, 1, 1e-5)],
                    "xyce": [(7, 2), (40, 2), (64, 2)] if case.endswith("switch") else [(5, 1), (32, 1), (64, 1)],
                    "ngspice": [(100, 100), (25, 100), (25, 25)]}
        for i in range(args.repeat):
            for engine, levels in settings.items():
                exe = getattr(args, engine)
                if not exe:
                    continue
                for level in levels if args.refine else levels[-1:]:
                    row = compare(exe.resolve(), case, engine, level, expected, args.rss)
                    row["repeat"] = i
                    print(json.dumps(row, allow_nan=False), flush=True)
                    if level == levels[-1] and not row["passed"]:
                        failed = True
    if failed:
        raise SystemExit("At least one final setting missed its budget. Inspect the JSON lines.")


if __name__ == "__main__":
    main()
