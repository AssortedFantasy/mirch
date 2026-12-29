"""Read Mirch binary traces with independent consumers. Requires NumPy and ngspice."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np


def readback(mirch, ngspice, directory, deck, signals):
    plots = {"csv": directory / "rise.csv", "raw": directory / "rise.raw", "npy": directory / "rise.npy"}
    args = [mirch, *deck]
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


def wide(mirch, directory):
    # Force a v2 header without an expensive transient. Verify every field
    # against the independent branch equations, including a literal backslash.
    path = directory / "bus.npy"
    names = [f"drive_{'x'*64}\\{i}" for i in range(1024)]
    deck = "".join(f"V{i} {pin} 0 {i+1}\nR{i} {pin} 0 {i+1}k\n" for i, pin in enumerate(names))
    subprocess.run([mirch, "-", "--trace", path], check=True, input=deck+".tran to=1u\n",
                   text=True, stdout=subprocess.DEVNULL, timeout=30)
    with path.open("rb") as f:
        assert f.read(8) == b"\x93NUMPY\x02\0"
    data = np.load(path, mmap_mode="r", allow_pickle=False, max_header_size=200_000)
    assert len(data.dtype.names) == 2049 and data["time"][-1] == 1e-6
    for i, pin in enumerate(names):
        assert np.all(data[f"v({pin})"] == i+1)
        np.testing.assert_allclose(data[f"i(V{i})"], -.001, rtol=1e-13, atol=0)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mirch", default="out/mirch")
    cli.add_argument("--ngspice", required=True, type=Path)
    args = cli.parse_args()
    rc = ["examples/filter.mi", "--experiment", "charge"]
    for deck, vectors in [
        (rc, ["v(src)", "v(out)", "i(drive)"]),
        (rc + ["--trace-probe", "high", "--trace-probe", "charge_in", "--trace-window", "1us", "2us"],
         ["v(high)", "i(charge_in)"]),
        (["tests/power/driver.cir", "--trace-probe", "work", "--trace-probe", "heat"],
         ["p(work)", "p(heat)"]),
        (["examples/physics/afterglow.cir", "--trace-probe", "sensor_peak"], ["delta_t(sensor_peak)"])
    ]:
        with tempfile.TemporaryDirectory() as tmp:
            readback(args.mirch, args.ngspice.resolve(), Path(tmp), deck, vectors)
    with tempfile.TemporaryDirectory() as tmp:
        wide(args.mirch, Path(tmp))


if __name__ == "__main__":
    main()
