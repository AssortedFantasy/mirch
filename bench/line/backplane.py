"""Coupled 4 Gb/s link with a via branch and two independent drivers."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

BITS = "0000101011110010"
UI_PS = 250
FIRST_PS = (1265, 1325, 1385)
CASES = ("open", "vtt50", "ac50_10p", "vtt75_tc2p2", "vtt75_tc2p2_damped")


def source(bits, offset):
    """0 to 1 V, 35 ps 10% to 90%, starting from a quiet low."""
    samples = ["0 0"]
    last = "0"
    for i, bit in enumerate(bits):
        t = offset + i * UI_PS
        samples.append(f"{t}p {last}")
        if bit != last:
            samples.append(f"{t + 43.75}p {bit}")
        last = bit
    return "PWL(" + " ".join(samples) + ")"


def deck(case="open", mode="tran", stub=0.08, jumper=1e-6):
    """Return a complete deck. Ports are measured looking into tx against 50 Ω."""
    if case not in CASES or mode not in ("tran", "ports"):
        raise ValueError((case, mode))
    if not (stub > 0 and jumper >= 0):
        raise ValueError((stub, jumper))
    tran = mode == "tran"
    lines = [f"* Coupled 4 Gb/s link, {case}"]
    if tran:
        lines += [f"Vmain d 0 {source(BITS, 500)}", "Rmain d tx 40",
                  f"Vside s 0 {source('01' * 8, 625)}", "Rside s ax 40", "Vmid mid 0 0.5"]
    else:
        lines.append("Rside ax 0 40")
    # Each section is a coupled pi pair. Combine touching half capacitors.
    for side, port in (("v", "tx"), ("a", "ax")):
        lines += [f"L{side}pkg {port} {side}0 1.4n", f"C{side}pkg {side}0 0 450f"]
    for i in range(17):
        half = i in (0, 16)
        lines.append(f"Cm{i} v{i} a{i} {45 if half else 90}f")
        for side in "va":
            node = f"{side}{i}"
            lines.append(f"C{node} {node} 0 {343.75 if half else 687.5}f")
            if i:
                lines += [f"R{node} {side}{i-1} m{node} 0.2", f"L{node} m{node} {node} 1.75n"]
        if i:
            lines.append(f"K{i} Lv{i} La{i} 0.14")
    # Three sections in each via. Back-drilling leaves 8% of the full stub.
    for side in "va":
        prev = f"{side}12"
        for i in range(3):
            node = f"stub{side}{i}"
            lines += [f"R{node} {prev} m{node} {0.05 * stub:g}",
                      f"L{node} m{node} {node} {600 * stub:g}p",
                      f"C{node} {node} 0 {300 * stub:g}f"]
            prev = node
    mid = "mid" if tran else "0"
    lines += ["Cside a16 0 1.1p", f"Raside a16 {mid} 50"]
    rx = "rx"
    if case.startswith("vtt75_tc2p2"):
        lines += ["Lp v16 rx 1.1n", "Lq rx tap 1.1n", "Kpeak Lp Lq 0.25",
                  f"Rterm tap {mid} 75"]
        if case == "vtt75_tc2p2_damped":
            lines.append("Rdamp v16 rx 1k")
    else:
        if jumper:
            lines.append(f"Rwire v16 rx {jumper:g}")
        else:
            rx = "v16"
        if case == "vtt50":
            lines.append(f"Rterm {rx} {mid} 50")
        elif case == "ac50_10p":
            lines += [f"Rterm {rx} tap 50", "Cterm tap 0 10p"]
    lines.append(f"Crx {rx} 0 1.1p")
    if tran:
        lines += [".tran to=6.2n maxstep=8p init=op",
                  f".measure peak v({rx}) max", f".measure trough v({rx}) min"]
        for phase, t0 in enumerate(FIRST_PS):
            for i in range(len(BITS)):
                lines.append(f".measure p{phase}_b{i} v({rx}) at={t0 + i*UI_PS}p")
    else:
        lines.append(".ac freq=1G")
    return "\n".join([*lines, ".end", ""])


def eye(samples):
    """Signed separation of worst-case levels for one sampling phase."""
    if len(samples) != len(BITS) or not all(map(math.isfinite, samples)):
        raise ValueError("Incomplete strobe pattern")
    return (min(x for bit, x in zip(BITS, samples) if bit == "1")
            - max(x for bit, x in zip(BITS, samples) if bit == "0"))


def assess(ports, tran):
    """Read CLI or SDK rows for a 100 MHz to 6 GHz sweep and the companion transient."""
    results = tran["results"]
    points = ports["points"]
    if len(points) != 119 or any(not math.isclose(p["hz"], 1e8 + 5e7*i)
                                 for i, p in enumerate(points)):
        raise ValueError("Expected 119 points from 100 MHz to 6 GHz")
    heights = [eye([results[f"p{phase}_b{i}"]["value"] for i in range(len(BITS))])
               for phase in range(len(FIRST_PS))]
    peaks = [abs(complex(*p["s"][0][0])) for p in points if p["hz"] <= 3e9]
    return dict(s11_db=20 * math.log10(max(peaks)), eye_v=max(heights),
                max_v=results["peak"]["value"], min_v=results["trough"]["value"])

TRIALS = [(case, 0.08) for case in CASES] + [("vtt75_tc2p2", 1.0)]
REFERENCE = Path(__file__).with_name("backplane-ng47.json")
PORT_ARGS = ("--port", "tx,0,50", "--linear", "100Meg", "6G", "119")


def ngspice(binary, case, stub, step):
    """Independent S11 from the source current plus direct transient FIND samples."""
    def run(text):
        (work / "job.cir").write_text(text)
        proc = subprocess.run([binary.resolve(), "-n", "-b", "job.cir"], cwd=work,
                              env=dict(NGSPICE_MEAS_PRECISION="17", LC_ALL="C", HOME=str(work),
                                       OMP_NUM_THREADS="1", PATH="/usr/bin:/bin"),
                              timeout=90, text=True, capture_output=True)
        if proc.returncode:
            raise ValueError(proc.stderr[-400:] + proc.stdout[-400:])
        return proc.stdout

    with TemporaryDirectory() as directory:
        work = Path(directory)
        run(deck(case, "ports", stub).partition(".ac")[0] + """Vtest tx 0 dc 0 ac 1
.control
set wr_singlescale
set numdgt=17
ac lin 119 100Meg 6G
wrdata input.txt real(i(Vtest)) imag(i(Vtest))
quit
.endc
.end
""")
        sweep = (work / "input.txt").read_text().splitlines()
        if len(sweep) != 119:
            raise ValueError("Incomplete ngspice sweep")
        magnitudes = []
        for i, line in enumerate(sweep):
            hz, real, imag = map(float, line.split())
            if not math.isclose(hz, 1e8 + 5e7*i):
                raise ValueError(line)
            y = -50 * complex(real, imag)
            if hz <= 3e9:
                magnitudes.append(abs((1 - y)/(1 + y)))
        text = deck(case, "tran", stub).partition(".tran")[0]
        text += f""".option reltol=1e-7 abstol=1e-13
.tran {step}p 6.2n 0 {step}p
.measure tran peak max v(rx)
.measure tran trough min v(rx)
"""
        for phase, offset in enumerate(FIRST_PS):
            for bit in range(len(BITS)):
                text += f".measure tran p{phase}_b{bit} find v(rx) at={offset + bit*UI_PS}p\n"
        output = run(text + ".end\n")
        samples = {k: float(v) for k, v in re.findall(
            r"^\s*(peak|trough|p\d+_b\d+)\s*=\s*(\S+)", output, re.M)}
        if len(samples) != 2 + len(BITS) * len(FIRST_PS):
            raise ValueError("Missing ngspice samples")
        return dict(s11_db=20 * math.log10(max(magnitudes)), samples=samples)


def replay(args):
    checks = {}
    requested = 2 * len(TRIALS)
    errors = []
    solved = 0
    seconds = 0.
    references = {} if args.ngspice else json.loads(REFERENCE.read_text())["cases"]
    for case, stub in TRIALS:
        key = f"{case}_{stub:g}"
        rows = {}
        start = perf_counter()
        for mode in ("ports", "tran"):
            command = [args.mirch, "ports", "-", *PORT_ARGS] if mode == "ports" else [args.mirch, "-"]
            if mode == "tran" and args.generic:
                command.append("--generic")
            try:
                proc = subprocess.run(command, input=deck(case, mode, stub), text=True,
                                      capture_output=True, timeout=90)
                row = json.loads(proc.stdout)
                if proc.returncode or row.get("status", "ok") != "ok":
                    raise ValueError(row.get("error", proc.stderr[-300:]))
                rows[mode] = row
                solved += 1
            except (ValueError, OSError, subprocess.TimeoutExpired) as e:
                errors.append(f"{key} {mode} {e}")
        if len(rows) != 2:
            seconds += perf_counter()-start
            continue
        result = assess(**rows)
        stats = rows["tran"]["stats"]
        result.update(steps=stats["steps"], method=stats["method"])
        seconds += perf_counter()-start
        checks[key] = result
        if args.ngspice:
            references[key] = ngspice(args.ngspice, case, stub, args.step)
        ref = references[key]
        result["s11_error_db"] = abs(result["s11_db"] - ref["s11_db"])
        delta = {k: abs(rows["tran"]["results"][k]["value"] - v)
                 for k, v in ref["samples"].items()}
        worst = max(delta, key=delta.get)
        result.update(worst_probe=worst, worst_error_v=delta[worst])
        if not delta[worst] <= 5e-6:
            errors.append(f"{key} {worst} differs by {delta[worst]:.6g} V")
        if not result["s11_error_db"] <= 1e-6:
            errors.append(f"{key} S11 differs by {result['s11_error_db']:.6g} dB")
    if args.save_reference and len(references) == len(TRIALS):
        args.save_reference.write_text(json.dumps(dict(step_ps=args.step, cases=references),
                                                  indent=2, allow_nan=False) + "\n")
    return dict(solved=solved, requested=requested, verified=not errors and solved == requested,
                errors=errors, seconds=seconds, cases=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path, help="rerun the reference with this executable")
    parser.add_argument("--step", type=float, default=.05, help="ngspice maximum step, ps")
    parser.add_argument("--save-reference", type=Path, help="write fresh ngspice samples")
    parser.add_argument("--generic", action="store_true", help="use SDIRK2 for transients")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    if args.save_reference and not args.ngspice:
        parser.error("--save-reference requires --ngspice")
    if not math.isfinite(args.step) or args.step <= 0:
        parser.error("--step must be positive and finite")
    report = replay(args)
    if args.json:
        print(json.dumps(report, allow_nan=False))
    else:
        for k, r in report["cases"].items():
            print(f"{k:20} {r['method']:10} {r['s11_db']:7.3f} dB  {r['eye_v'] * 1000:8.3f} mV"
                  f"  max error {r['worst_error_v'] * 1e6:6.2f} µV")
        print(f"{report['solved']}/{report['requested']} solved in {report['seconds']:.3f} s")
        for error in report["errors"]:
            print(error)
    return 0 if report["verified"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
