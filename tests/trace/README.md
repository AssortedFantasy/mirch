# Trace export checks

See [waveform formats and selection](../../docs/trace.md) for the file contract.

## Verify interoperability

```sh
python3 tests/trace/check.py out/mirch
# Optional, with NumPy. Each reference flag can be omitted independently.
python3 tests/trace/roundtrip.py --ngspice out/references/bin/ngspice-47
make shared
python3 tests/trace/roundtrip.py --library out/libmirch.so
```

The core check reconstructs the payload from the CSV and independently
checks both headers. The optional check opens a
2,049-field array in NumPy. With ngspice it also compares CSV against
re-exports of voltage, current, temperature rise and power. With the
[shared library](../../lib/README.md), it verifies the plot and VCD
reader against in-memory views after four parameter edits, two missed
crossings and a session close. Use `out/libmirch.dylib` on macOS.

## What does saving every node cost?

[throughput.py](throughput.py) drives a bank of 64 RC taps with one
trapezoidal pulse. A three-point sweep changes the series resistances,
then a separate run adds a tap. Each point starts a new process. The
timer includes deck generation, solving, writing and reading all
columns with NumPy. Outside the timer the script checks every archived
sample against the CSV and all capacitor voltages and source currents
against independent ramp and exponential solutions.

```sh
MIRCH_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 tests/trace/throughput.py --pairs 6
```

Medians in milliseconds from six runs with alternating format order on
a shared Linux x86-64 host, GCC 13.3, NumPy 2.5.5, warm filesystem cache.
Measured with the core and timing driver from `d5cfe38`.

| Fresh processes | CSV | SPICE raw | NumPy |
|---|---:|---:|---:|
| 64 taps | 240 | 41 | 39 |
| Three resistance settings | 721 | 120 | 120 |
| 65 taps | 250 | 41 | 41 |

The 10,532-row nominal trace occupied 14.68 MB as CSV and 5.65 MB
in either binary format. Maximum error across all runs was below
0.12 µV and 2.41 nA. This workload spends substantial time converting
text. Smaller probe sets, more expensive devices and slower storage
can change the relative costs.
