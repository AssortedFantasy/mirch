"""ASAP7 carry propagation stress test. See tests/linear/README.md."""

import argparse
from bisect import bisect_left
from itertools import pairwise, product
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

if __package__:
    from .adders import ROOT, VDD, cell
else:
    from adders import ROOT, VDD, cell

sys.path.insert(0, str(ROOT))
from bench.asap7 import cards
from tools.pdk import source_cache

CONTROLS = {"loose": (1e-3, 1e-6), "std": (1e-5, 1e-8), "rel": (2e-6, 1e-8),
            "tight": (2e-6, 2e-9), "very": (1e-6, 1e-9)}
TITLE = "* asap7 ripple adder tran"


def sources(bits):
    return ["bat", "return", "carry"] + [f"{k}{i}" for i in range(bits) for k in "ab"]


def circuit(bits, case):
    # Double the launch window for 16 bits so the carry can reach the end.
    m = bits // 8
    offset = 400*m if case == "power" else 0
    stop = offset + 250*m
    high = "pwl(0 0 50p .7)" if offset else str(VDD)
    rows = [f"Vbat raw 0 {high}", "Rfeed raw rail 1e-4", "Vreturn ref 0 0", *cell("28t_out")]
    falling = case == "reverse"
    for i in range(bits):
        a, b = ("0", high) if falling and i % 2 else (high, "0")
        rows.extend([f"Va{i} a{i} 0 {a}", f"Vb{i} b{i} 0 {b}"])
    edge = "0.7 0" if falling else "0 0.7"
    rows.append(f"Vcarry c0 0 pulse({edge} {offset+20}p 10p 10p {m*200}p {m*500}p)")
    for i in range(bits):
        rows.extend([f"Xb{i} a{i} b{i} c{i} s{i} c{i+1} rail ref bit", f"Cs{i} s{i} 0 1f"])
    return rows, offset, stop


def deck(process, bits, case, control):
    body, start, stop = circuit(bits, case)
    rtol, atol = CONTROLS[control]
    rows = [TITLE, f'.lib "{process}/process.lib" tt', f".options reltol={rtol} vntol={atol}",
            *body, f".tran 1p {stop}p"]
    direction = "FALL" if case == "reverse" else "RISE"
    edge = f"VAL=0.35 {direction}=1" + (f" from={start}p" if start else "")
    rows.append(f".measure tran tcarry TRIG v(c0) {edge} TARG v(c{bits}) {edge}")
    if case != "timing":
        # Source charges are positive into the source. The only remaining
        # paths to ground are the explicit 1 fF loads on every sum bit.
        rows.extend(f".measure q{x} i(V{x}) integral from={start}p" for x in sources(bits))
        for node in [f"s{i}" for i in range(bits)] + [f"c{bits}"]:
            # The sum can switch *after* the carry. Check every bit until
            # 5 ps before the opposite input ramp begins.
            sample = start + 25 + 200*(bits//8)
            high = node.startswith("c") != (case == "reverse")
            band = "lower=.63 upper=.77" if high else "lower=-.07 upper=.07"
            rows.append(f".measure ready_{node} v({node}) settled {band} from={start+25}p to={sample}p")
            for key, ps in (("pre", start), ("post", sample), ("end", stop)):
                rows.append(f".measure {key}_{node} v({node}) at={ps}p")
    return "\n".join(rows + [".end", ""])


def reference(args, bits, step):
    before = time.monotonic()
    body, start, stop = circuit(bits, "power")
    # Translate from the pinned upstream cards independently of process.lib.
    rows = [TITLE, *["N"+line[1:] if line.startswith("M") else line for line in body]]
    for name, fields in cards.parse(cards.source(args.cache, "tt")).items():
        params = " ".join(f"{k}={v}" for k, v in fields.items())
        rows.append(f'.model {name} bsimcmg_107 (devtype={int(name.startswith("n"))} {params})')
    signals = ["v(c0)", f"v(c{bits})", "i(vbat)"] + [f"v(s{i})" for i in range(bits)]
    probes = " ".join(signals)
    rtol, qtol = (2e-7, 1e-22) if args.ref_fine else (1e-6, 1e-21)
    rows.extend([f".option klu method=gear maxord=2 abstol=1e-12 reltol={rtol} vntol=1e-8 chgtol={qtol}",
                 ".control", "pre_osdi ./process.osdi", "set numdgt=17", "set num_threads=1",
                 "set wr_singlescale", "set wr_vecnames", f"save {probes}",
                 f"tran {step}p {stop}p 0 {step}p", f"wrdata wave {probes}", ".endc", ".end", ""])
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "process.osdi").symlink_to(args.osdi)
        (path / "ref.cir").write_text("\n".join(rows))
        proc = subprocess.run([args.ngspice, "-n", "-b", "ref.cir"], cwd=path, timeout=args.timeout,
                              text=True, capture_output=True,
                              env=dict(os.environ, OMP_THREAD_LIMIT="1", OPENBLAS_NUM_THREADS="1"))
        log = proc.stderr + proc.stdout
        problems = [line for line in log.splitlines()
                    if any(w in line.lower() for w in ("aborted", "warning", "error:", "singular"))]
        if proc.returncode or problems:
            raise ValueError(f"ngspice failed with exit {proc.returncode} {problems[:3] or log[-500:]}")
        if "Using KLU as Direct Linear Solver" not in log:
            raise ValueError("reference requires ngspice with KLU")
        with (path / "wave").open() as f:
            if f.readline().lower().split() != ["time", *signals]:
                raise ValueError("unexpected ngspice columns")
            data = [tuple(map(float, line.split())) for line in f]
    if len(data) < 2 or any(len(row) != len(signals)+1 or not all(map(math.isfinite, row)) for row in data):
        raise ValueError("invalid reference data")
    t, cin, cout, current, *sums = zip(*data)
    if t[0] != 0 or abs(t[-1] - stop*1e-12) > 1e-21 or any(b <= a for a, b in pairwise(t)):
        raise ValueError("incomplete or unordered reference")
    # Ignore startup pulses. Reject any ambiguous carry during the data window.
    launch = start*1e-12

    def crossing(y):
        edges = [a+(b-a)*(.35-x)/(z-x) for (a, b), (x, z) in zip(pairwise(t), pairwise(y))
                 if a >= launch and x < .35 <= z]
        if len(edges) != 1:
            raise ValueError(f"expected one rising edge after {launch}, got {edges}")
        return edges[0]

    def sample(y, when, j):
        return y[j-1] + (y[j]-y[j-1])*(when-t[j-1])/(t[j]-t[j-1])

    # Walk backwards from capture to the last band entry. This treats a
    # transient logic glitch after the first threshold as unsettled.
    capture = (start + 25 + 200*(bits//8))*1e-12

    def ready(y, logic):
        j = bisect_left(t, capture)
        upper = sample(y, capture, j)
        if abs(upper-logic) > .07:
            raise ValueError("reference missed the capture window")
        right = capture
        for i in range(j-1, -1, -1):
            if abs(y[i]-logic) > .07:
                bound = logic + math.copysign(.07, y[i]-logic)
                return t[i] + (right-t[i])*(bound-y[i])/(upper-y[i])
            if t[i] <= launch:
                break
            upper, right = y[i], t[i]
        raise ValueError("reference missing transition")

    latest = max(ready(cout, VDD), *(ready(y, 0) for y in sums))
    j = bisect_left(t, launch)
    first = sample(current, launch, j)
    q = math.fsum((b-a)*(x+y)*.5 for (a, b), (x, y) in
                  zip(pairwise((launch, *t[j:])), pairwise((first, *current[j:]))))
    trigger = crossing(cin)
    return {"delay_s": crossing(cout)-trigger, "word_s": latest-trigger, "supply_C": q,
            "step_ps": step, "reltol": rtol, "chgtol": qtol, "wall_s": time.monotonic()-before}


def compare(row, previous, label):
    for key, limit in (("delay_s", 50e-15), ("word_s", 50e-15), ("supply_C", 1e-18*row["bits"])):
        if key in previous and key in row and abs(row[key]-previous[key]) > limit:
            raise ValueError(f"{key} differs from {label} ({previous[key]}) by more than {limit}")


def simulate(args, net, method, row):
    cmd = [args.mirch, "--osdi", args.osdi, "--generic", "--profile", "-"]
    if method != "auto":
        cmd.append("tran.method="+method)
    proc = subprocess.run(cmd, input=net, text=True, capture_output=True, timeout=args.timeout)
    try:
        data = json.loads(proc.stdout)
    except json.JSONDecodeError as e:
        raise ValueError(f"Mirch returned {proc.returncode} with invalid JSON {proc.stderr[-500:]}") from e
    if proc.returncode or data["status"] != "ok":
        raise ValueError(data.get("error", proc.stderr or data["status"]))
    stats = data["stats"]
    row.update(chosen=stats["method"], dispatch=stats.get("dispatch"), steps=stats["steps"],
               rejected=stats["rejected"], solves=stats["solves"], newton=stats["newton"],
               factors=stats["factors"], eta=stats["worst_backward_error"],
               device_evaluations=stats["profile"]["device_evaluations"],
               devices_s=stats["profile"]["device_seconds"], linear_s=stats["profile"]["linear_seconds"])
    if not (0 <= row["eta"] <= 1e-10 and (method == "auto" or method == row["chosen"])):
        raise ValueError("unexpected linear error or integration method")
    values = {}
    for key, result in data["results"].items():
        unit = "s" if key.startswith(("tcarry", "ready_")) else "C" if key.startswith("q") else "V"
        if result["status"] != "ok" or result["unit"] != unit or not math.isfinite(result["value"]):
            raise ValueError((key, result))
        values[key] = result["value"]
    return values


def run(args, bits, case, control, method, row):
    before = time.monotonic()
    net = deck(args.process, bits, case, control)
    values = simulate(args, net, method, row)
    start = 400*(bits//8) if case == "power" else 0
    row.update(delay_s=values["tcarry"])
    trigger = values["tcarry.trig"]
    if (abs(trigger - (start+25)*1e-12) > 1e-17 or
            abs(values["tcarry.targ"]-trigger-row["delay_s"]) > 1e-21 or
            not 0 < row["delay_s"] < bits*25e-12):
        raise ValueError("missed launch or late carry")
    if case != "timing":
        # The operands are complements. Before carry-in the result must
        # be all ones. With carry-in it must be all zeros with carry-out.
        error = 0
        for key, carry in (("pre", case == "reverse"), ("post", case != "reverse")):
            for i in range(bits+1):
                name = f"s{i}" if i < bits else f"c{bits}"
                want = VDD if (i == bits) == carry else 0
                error = max(error, abs(values[f"{key}_{name}"]-want))
        delta = 1e-15 * math.fsum(values[f"end_s{i}"]-values[f"pre_s{i}"] for i in range(bits))
        balance = math.fsum(values["q"+x] for x in sources(bits)) + delta
        settled = max(values[f"ready_s{i}"] for i in range(bits))
        word = max(settled, values[f"ready_c{bits}"]) - trigger
        row.update(supply_C=values["qbat"], balance_C=balance, logic_error_V=error, word_s=word)
        if not row["delay_s"] <= word <= bits*25e-12:
            raise ValueError("word settles before carry threshold or after capture")
        if error > VDD/10 or not values["qbat"] < 0 or abs(balance) > 2e-19*bits:
            raise ValueError("incorrect output word, supply polarity or integrated KCL")
    row["wall_s"] = time.monotonic()-before


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mirch", type=Path, default=ROOT / "out/mirch")
    p.add_argument("--process", type=Path, default=ROOT / "out/process/asap7-corners")
    p.add_argument("--osdi", type=Path, help="CMG module (default PROCESS/process.osdi)")
    p.add_argument("--bits", type=int, nargs="+", choices=[8, 16], default=[8])
    p.add_argument("--case", nargs="+", choices=["timing", "charge", "power", "reverse"], default=["timing"])
    p.add_argument("--control", nargs="+", choices=CONTROLS, default=["std"])
    p.add_argument("--method", nargs="+", choices=["auto", "bdf", "sdirk2", "trap"], default=["auto"])
    p.add_argument("--timeout", type=float, default=180)
    p.add_argument("--ngspice", type=Path, help="compare the power case to ngspice 47")
    p.add_argument("--ref-step", type=float, default=.25, help="ngspice maximum step in ps")
    p.add_argument("--ref-fine", action="store_true", help="tighten ngspice reltol and chgtol")
    p.add_argument("--cache", type=Path, default=source_cache("asap7", None))
    args = p.parse_args()
    args.process = args.process.resolve()
    args.osdi = args.osdi.resolve() if args.osdi else args.process / "process.osdi"
    if not math.isfinite(args.timeout) or args.timeout <= 0:
        p.error("expected a positive --timeout in seconds")
    if args.ngspice:
        if not math.isfinite(args.ref_step) or args.ref_step <= 0:
            p.error("expected a positive --ref-step in ps")
        if "power" not in args.case:
            p.error("--ngspice requires --case power")
        args.ngspice = args.ngspice.resolve()
    elif args.ref_fine:
        p.error("--ref-fine requires --ngspice")
    failed = False
    refs = {}
    first = {}
    errors = (ValueError, KeyError, OSError, subprocess.SubprocessError)
    for bits, case, control, method in product(args.bits, args.case, args.control, args.method):
        row = dict(bits=bits, case=case, control=control, method=method)
        try:
            run(args, bits, case, control, method, row)
            if case == "power" and args.ngspice:
                if bits not in refs:
                    try:
                        refs[bits] = reference(args, bits, args.ref_step)
                    except errors as error:
                        refs[bits] = {"error": str(error)}
                ref = row["reference"] = refs[bits]
                if "error" in ref:
                    raise ValueError(ref["error"])
                compare(row, ref, "ngspice")
            # Timing and charge use the same circuit and drive. Adding
            # measurements can change the step grid, but not the answer.
            for kind in ("timing", "charge") if case in ("timing", "charge") else (case,):
                if (bits, kind) in first:
                    compare(row, first[bits, kind], f"first {kind} run")
            first.setdefault((bits, case), row)
        except errors as error:
            row["error"] = str(error)
            failed = True
        print(json.dumps(row), flush=True)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
