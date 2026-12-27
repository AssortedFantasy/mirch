"""Independent ngspice screen using the public amplifier and sampled waveforms."""

import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


AMPLIFIER = Path(__file__).resolve().parents[2] / "bench/ac/amplifier.cir"


def _settling(wave):
    """Interpolate the last band entry, relative to the end of the input ramp."""
    if (wave[0][0] != 0 or not math.isclose(wave[-1][0], 500e-9, rel_tol=1e-12)
            or any(t >= u for (t, _), (u, _) in zip(wave, wave[1:]))):
        raise ValueError("Incomplete or unordered ngspice transient")
    for i in reversed(range(len(wave))):
        t, v = wave[i]
        if not 0.8792 <= v <= 0.8808:
            if i == len(wave) - 1:
                return None
            u, w = wave[i + 1]
            edge = 0.8792 if v < 0.8792 else 0.8808
            return max(0.0, t + (u - t) * (edge - v) / (w - v) - 11e-9)
    return 0.0


def reference(c_pf, load_pf, ngspice, extra=False):
    """Return DC bias, sampled peaking, half-power lower bracket and settling."""
    if any(not math.isfinite(v) or v <= 0 for v in (c_pf, load_pf)):
        raise ValueError("Expected positive finite capacitances in pF")
    circuit, sep, _ = AMPLIFIER.read_text().partition(".ac freq")
    if not sep:
        raise ValueError("Expected the amplifier AC fixture")
    for old, new in [
        ("Cmiller zero out 1.2p", f"Cmiller zero out {float(c_pf)}p"),
        ("Cload out 0 2.5p", f"Cload out 0 {float(load_pf)}p"),
        ("Vsignal input ref 0 ac 1", "Vsignal input ref dc 0 ac 1 pwl(0 0 10n 0 11n 40m)"),
    ]:
        if circuit.splitlines().count(old) != 1:
            raise ValueError(f"Expected one amplifier card {old!r}")
        circuit = circuit.replace(old + "\n", new + "\n")
    with TemporaryDirectory() as directory:
        root = Path(directory)
        if extra:
            sample = "ac lin 1 11.4Meg 11.4Meg\nwrdata extra.txt mag(v(out))"
        else:
            sample = ""
        (root / "case.cir").write_text(circuit + f""".option reltol=1e-8 abstol=1e-15 vntol=1e-10 method=gear
.control
set num_threads=1
set numdgt=17
set wr_singlescale
op
wrdata bias.txt v(out)
ac dec 50 1 1G
wrdata gain.txt mag(v(out))
ac lin 1 5Meg 5Meg
wrdata limit.txt mag(v(out))
{sample}
tran 50p 500n 0 50p
wrdata wave.txt v(out)
quit
.endc
.end
""")
        run = subprocess.run([Path(ngspice).absolute(), "-n", "-b", "case.cir"], cwd=root,
                             text=True, capture_output=True, timeout=30)
        log = run.stdout + run.stderr
        if run.returncode or any(word in log.lower() for word in ("error", "warning", "aborted")):
            raise RuntimeError(f"ngspice failed or reported a warning\n{log}")

        def read(name):
            rows = [tuple(map(float, line.split())) for line in (root / name).read_text().splitlines()]
            if not rows or any(len(r) != 2 or not all(map(math.isfinite, r)) for r in rows):
                raise ValueError(f"Invalid ngspice data in {name}")
            return rows

        (_, bias), = read("bias.txt")
        ac = sorted(read("gain.txt") + read("limit.txt") + (read("extra.txt") if extra else []))
        wave = read("wave.txt")
    expected = sorted([10 ** (i / 50) for i in range(451)] + [5e6] + ([11.4e6] if extra else []))
    if len(ac) != len(expected) or any(not math.isclose(f, hz, rel_tol=1e-12)
                                      for (f, _), hz in zip(ac, expected)):
        raise ValueError("Incomplete ngspice frequency grid")
    if ac[0][1] <= 0 or any(g < 0 for _, g in ac):
        raise ValueError("Invalid ngspice AC magnitude")
    low = ac[0][1]
    first = next((i for i, (_, gain) in enumerate(ac) if gain < low / math.sqrt(2)), len(ac))
    return dict(bias_V=bias, peak_dB=20 * math.log10(max(g for _, g in ac) / low),
                bandwidth_Hz=ac[first - 1][0], settling_s=_settling(wave))


if __name__ == "__main__":
    import argparse
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ngspice", type=Path, help="path to ngspice 47")
    parser.add_argument("c_pf", type=float)
    parser.add_argument("load_pf", type=float)
    args = parser.parse_args()
    print(json.dumps(reference(args.c_pf, args.load_pf, args.ngspice), allow_nan=False))
