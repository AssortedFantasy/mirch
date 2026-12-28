"""Cross-check a 2.4 GHz LNA's gain, noise densities and noise figure with ngspice."""

import argparse
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

DECK = Path(__file__).with_suffix(".cir")
CASES = list(itertools.product((.72, .77, .8), (.5, 2, 5), (False,))) + [(.77, 2, True)]


def reference(ngspice, bias, emitter, load_noise):
    # Measure the source contribution independently in ngspice. The factors
    # of k and the signal gain cancel in the ratio of output powers.
    deck = DECK.read_text().split(".ac ")[0]
    deck = deck.replace("bias=0.77 emitter=2n", f"bias={bias} emitter={emitter}n")
    if not load_noise:
        deck = deck.replace("Rload supply out 500", "Rload supply out 500 noisy=0")
    deck += """.control
set numdgt=17
set wr_singlescale
noise v(out) Vin lin 2 2.4G 2.5G 1
setplot noise1
wrdata spectrum.dat onoise_spectrum inoise_spectrum onoise_rs
quit
.endc
.end
"""
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "lna.cir"
        path.write_text(deck)
        proc = subprocess.run([ngspice, "-n", "-b", path.name], cwd=directory, timeout=15,
                              capture_output=True, text=True)
        table = path.with_name("spectrum.dat")
        if proc.returncode or not table.exists():
            raise ValueError(proc.stderr or proc.stdout[-500:])
        return [tuple(map(float, line.split())) for line in table.read_text().splitlines()]


def run(mirch, bias, emitter, load_noise):
    cmd = [mirch, "noise", DECK, "--input", "Vin", "--source-resistor", "Rs",
           "--band", "2.4G", "2.5G", "2", f"bias={bias}", f"emitter={emitter}n"]
    if not load_noise:
        cmd.extend(("--mute-noise", "Rload"))
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
    data = json.loads(proc.stdout)
    if proc.returncode or data["status"] != "ok":
        raise ValueError(data.get("error", data["status"]))
    return data["results"]["gain"]["points"], data["stability"]["status"]


def compare(point, ref):
    hz, out, inp, source = ref
    if hz != point["hz"]:
        raise ValueError(f"frequency mismatch at {hz} Hz")
    gain = math.hypot(point["gain_real"], point["gain_imag"])
    factor = 1 + 300.15/290*((out/source)**2-1)
    nf = 10*math.log10(factor)
    return dict(frequency_hz=hz, gain=gain, noise_figure_db=point["noise_figure_db"],
                ngspice_figure_db=nf, figure_error_db=point["noise_figure_db"]-nf,
                gain_relative_error=gain/(out/inp)-1,
                output_asd_relative_error=math.sqrt(point["output_psd"])/out-1,
                input_asd_relative_error=math.sqrt(point["input_psd"])/inp-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path, required=True)
    args = parser.parse_args()
    rows, errors = [], []
    seconds, solved = 0., 0
    for case in CASES:
        bias, emitter, load_noise = case
        try:
            start = time.perf_counter()
            try:
                points, status = run(args.mirch.resolve(), *case)
            finally:
                seconds += time.perf_counter()-start
            solved += len(points)
            if status != "stable":
                errors.append(f"{case}: expected stable receiver, got {status}")
            refs = reference(args.ngspice.resolve(), *case)
            for point, ref in zip(points, refs, strict=True):
                row = dict(bias_v=bias, emitter_nh=emitter, load_noise=load_noise,
                           stability=status, **compare(point, ref))
                rows.append(row)
                for field, limit in (("gain_relative_error", 1e-6),
                                     ("output_asd_relative_error", 1e-6),
                                     ("input_asd_relative_error", 1e-6),
                                     ("figure_error_db", 1e-5)):
                    if not math.isfinite(row[field]) or abs(row[field]) > limit:
                        errors.append(f"{case} at {point['hz']} Hz: {field} = {row[field]}")
        except (ValueError, OSError, ArithmeticError, subprocess.SubprocessError) as exc:
            errors.append(f"{case}: {exc}")
    requested = 2*len(CASES)
    if not len(rows) == solved == requested:
        errors.append(f"Expected {requested} frequencies, solved {solved} and compared {len(rows)}")
    verified = not errors
    print(json.dumps(dict(requested=requested, solved=solved, verified=verified,
                          seconds=seconds, errors=errors, rows=rows), allow_nan=False))
    return 0 if verified else 1


if __name__ == "__main__":
    raise SystemExit(main())
