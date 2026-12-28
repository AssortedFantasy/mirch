"""Can the 2.4 GHz LNA reject both third-order products by 30 dB?"""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from mirch._worker import WorkerError, decode


MODES = {"a": (1, 0), "b": (0, 1), "low": (2, -1), "high": (-1, 2)}
# ngspice 47 transient, 320 to 330 ns, 0.5 ps. Peak volts in MODES order.
REFERENCE = {
    .02: (.13432085378695424, .12628358956827698, .0014859923668873076, .0008481385830458563),
    .04: (.27279692056110943, .2574203383398862, .009325606691843416, .004908230811185957),
}
LIMIT = .001


def deck(peak, transient=False):
    def drive(f):
        return f"sin(0 {peak} {f} 0 0 90)" if transient else f"tone(0 {peak} {f} 0)"

    circuit, analysis, _ = Path(__file__).with_name("lna.cir").read_text().partition(".ac freq=")
    before, vin, after = circuit.partition("Vin src 0 0 ac 1")
    if not vin or not analysis:
        raise ValueError("LNA fixture changed")
    return before + f"Va x 0 {drive('2.4g')}\nVb src x {drive('2.5g')}" + after


def harmonic(exe, peak, order):
    text = deck(peak) + f".hb freq=2.4g harmonics={order} freq2=2.5g harmonics2={order} rtol=1e-7\n"
    for key, (i, j) in MODES.items():
        text += f".measure {key} v(out) mag k={i} l={j}\n"
    proc = subprocess.run([exe, "-"], input=(text + ".end\n").encode(), capture_output=True, timeout=10)
    row = decode(proc.stdout)
    if proc.returncode or row["status"] != "ok" or row["solve"] != "ok":
        raise ValueError(row.get("error", f"exit {proc.returncode}, status {row['status']}"))
    result = {}
    for key in MODES:
        m = row["results"][key]
        if (m["unit"] != "V" or m["status"] != "ok" or type(m["value"]) not in (int, float)
                or not math.isfinite(m["value"]) or m["value"] <= 0):
            raise ValueError(f"invalid {key} magnitude {m}")
        result[key] = m["value"]
    return result


def transient(exe, peak, start_ns, ps):
    """Project a coherent 10 ns window using ngspice's uniform time grid."""
    text = deck(peak, True) + f""".options interp reltol=1e-6 abstol=1e-14 vntol=1e-10
.control
set numdgt=17
tran {ps}p {start_ns+10}n {start_ns}n {ps}p
let count=length(time)
print count
"""
    for key, (i, j) in MODES.items():
        text += f"""let theta = 2*pi*{(24*i + 25*j)*1e8}*time
let probe_{key}=2*sqrt(mean(v(out)*cos(theta))^2+mean(v(out)*sin(theta))^2)
print probe_{key}
"""
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "lna.cir").write_text(text + "quit\n.endc\n.end\n")
        proc = subprocess.run([exe.absolute(), "-n", "-b", "lna.cir"], cwd=tmp, text=True,
                              capture_output=True, timeout=60)
    # .options interp explicitly requests uniform interpolation for the DFT.
    log = (proc.stdout + proc.stderr).replace("Warning: Interpolated raw file data!\n", "")
    result = {k: float(v) for k, v in re.findall(r"^probe_(\w+) = (\S+)$", log, re.M)}
    count = re.search(r"^count = (\S+)$", log, re.M)
    if (proc.returncode or re.search("warning|error|aborted", log, re.I) or "ngspice-47" not in log
            or not count or float(count[1]) != 10000 / ps or result.keys() != MODES.keys()
            or not all(math.isfinite(v) and v > 0 for v in result.values())):
        raise ValueError(f"invalid ngspice 47 transient: {log[-500:]}")
    return result


def assess(values, target):
    rejection = 20 * math.log10(min(values["a"], values["b"]) / max(values["low"], values["high"]))
    return dict(peak_V=values, rejection_dB=rejection, meets_limit=rejection >= 30,
                worst_relative_error=max(abs(values[key] / target[key] - 1) for key in MODES))


def run(mirch, ngspice):
    solved, errors, rows = 0, [], {}
    start = time.perf_counter()
    for peak, reference in REFERENCE.items():
        target = dict(zip(MODES, reference, strict=True))
        cases = rows[str(peak)] = {}
        for order in (4, 5):
            try:
                result = harmonic(mirch, peak, order)
                solved += 1
                cases[f"hb{order}"] = assess(result, target)
            except (KeyError, ValueError, TypeError, OSError, WorkerError, subprocess.TimeoutExpired) as e:
                errors.append(f"{peak} V order {order}: {e}")
    seconds = time.perf_counter() - start
    for peak, reference in REFERENCE.items():
        target = dict(zip(MODES, reference, strict=True))
        cases = rows[str(peak)]
        cases["reference"] = assess(target, target)
        if ngspice:
            for ns, ps in ((230, 1), (320, .5)):
                try:
                    cases[f"ng_{ns}ns_{ps}ps"] = assess(transient(ngspice, peak, ns, ps), target)
                except (ValueError, OSError, subprocess.TimeoutExpired) as e:
                    errors.append(f"{peak} V ngspice: {e}")
        for mode, row in cases.items():
            if row["worst_relative_error"] > LIMIT or row["meets_limit"] != (peak == .02):
                errors.append(f"{peak} V {mode}: {row}")
    return dict(requested=4, solved=solved, errors=errors, verified=not errors, seconds=seconds,
                rows=rows, relative_limit=LIMIT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path, help="repeat the two transient reference grids")
    args = parser.parse_args()
    report = run(args.mirch, args.ngspice)
    print(json.dumps(report, allow_nan=False))
    sys.exit(int(not report["verified"]))
