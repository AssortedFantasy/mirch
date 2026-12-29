# Read a transient waveform

Use `--trace` to inspect the samples behind a measurement. Each command
creates a new file. Run from the repository root after building Mirch.

```sh
out/mirch examples/filter.mi --experiment charge --trace rise.raw
out/mirch examples/filter.mi --experiment charge --trace detail.npy \
  --trace-probe high --trace-probe charge_in --trace-window 1us 2us
```

Run `out/mirch plot rise.raw -o rise.html` for an
[offline plot](../../docs/plot.md), or [export VCD](../../tools/vcd.md)
to compare threshold crossings in GTKWave. In ngspice, `load rise.raw`
then `plot v(out)`.

In Python, memory-map just the rows you need or use the
[in-process library](../../lib/README.md#in-memory-waveforms) to avoid a
file. Mirch writes both binary formats without NumPy or ngspice.

```python
import numpy as np
x = np.load("detail.npy", mmap_mode="r", allow_pickle=False)
print(x.dtype.names)    # ('time', 'high[V]', 'charge_in[A]')
print(x["time"][-1], x["high[V]"][-1])
```

| File suffix | Contents |
|---|---|
| `.raw` | One ngspice binary transient plot with real double-precision samples in native byte order. The first vector is time in seconds. |
| `.npy` | One structured NumPy array with named float64 fields in CSV order. Each record is one sample. The header declares byte order. |
| Any other | CSV with a header and 17 significant digits. |

Suffix matching ignores ASCII case. The full trace contains node
potentials and branch unknowns, including internal states. Selecting
probes records the physical signal behind each named primitive measurement,
in request order. For example, `charge_in` integrates current. Its waveform
is in amperes. In the SPICE plot, selected vectors use the measurement
name in `v(name)`, `i(name)`, `p(name)` or `delta_t(name)`. A temperature
rise is a difference in kelvins. The full CSV and NumPy field names keep
the older `v(...)` notation for private temperature nodes.

- Tracing can change the solution method. Compare measurements from the
  same run. The format, window and column selection leave the time grid
  alone. A jump can have a second sample at the next representable time.
  Do not assume uniform spacing. An empty window gives zero rows.
- Check the result status. A missing crossing can leave a complete and
  useful waveform. On a solver or write error, a CSV may be partial.
  Binary files appear only after finalizing the row count and closing
  the file. Publication requires a filesystem supporting hard links.
  A forced process kill can strand a private `.mirch-trace-*` sibling.
- For a wide trusted NumPy trace, raise `max_header_size` on load if
  the list of fields exceeds the reader's default limit. For SPICE raw,
  choose short distinct probe names. The ngspice reader expects a variable
  line under 512 bytes and a signed 32-bit sample count. Use
  `--ask 'peak v(out) max' --trace-probe peak` to avoid spaces in a raw
  vector name. `--record` reports `request.trace_format` alongside the path.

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
Measured at `11705e1` with the writer error checks in this change.

| Fresh processes | CSV | SPICE raw | NumPy |
|---|---:|---:|---:|
| 64 taps | 243 | 41 | 40 |
| Three resistance settings | 778 | 126 | 126 |
| 65 taps | 320 | 61 | 67 |

The 10,532-row nominal trace occupied 14.68 MB as CSV and 5.65 MB
in either binary format. Maximum error across all runs was below
0.12 µV and 2.41 nA. This workload spends substantial time converting
text. Smaller probe sets, more expensive devices and slower storage
can change the relative costs.
