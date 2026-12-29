"""Read Mirch binary traces with independent consumers. Requires NumPy and ngspice."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def readback(mirch, ngspice, directory, selected):
    plots = {"csv": directory / "rise.csv", "raw": directory / "rise.raw", "npy": directory / "rise.npy"}
    args = [mirch, "examples/filter.mi", "--experiment", "charge"]
    signals = ["v(src)", "v(out)", "i(drive)"]
    if selected:
        args += ["--trace-probe", "high", "--trace-probe", "charge_in", "--trace-window", "1us", "2us"]
        signals = ["v(high)", "i(charge_in)"]
    for path in plots.values():
        subprocess.run([*args, "--trace", path], check=True, stdout=subprocess.DEVNULL, timeout=30)
    data = np.load(plots["npy"], mmap_mode="r", allow_pickle=False)
    with plots["csv"].open() as f:
        assert data.dtype.names == tuple(f.readline().strip().split(","))
        expected = np.loadtxt(f, delimiter=",")
    np.testing.assert_array_equal(data.view("=f8").reshape(expected.shape), expected)
    control = directory / "read.cir"
    control.write_text(f"""* Read the saved plot without simulating the circuit
.control
load rise.raw
set numdgt=16
set wr_singlescale
wrdata rows.txt {' '.join(signals)}
quit
.endc
.end
""")
    run = subprocess.run([ngspice, "-n", "-b", control.name], cwd=directory, text=True,
                         timeout=30, capture_output=True)
    if run.returncode or not (directory / "rows.txt").is_file():
        raise RuntimeError(run.stderr + run.stdout)
    actual = np.loadtxt(directory / "rows.txt")
    np.testing.assert_allclose(actual, expected, rtol=3e-16, atol=0)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mirch", default="out/mirch")
    cli.add_argument("--ngspice", required=True, type=Path)
    args = cli.parse_args()
    for selected in (False, True):
        with tempfile.TemporaryDirectory() as tmp:
            readback(args.mirch, args.ngspice.resolve(), Path(tmp), selected)


if __name__ == "__main__":
    main()
