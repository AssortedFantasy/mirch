# Read a transient waveform

Use `--trace` to inspect the samples behind a measurement. Each command
creates a new file. Run from the repository root after building Mirch.

```sh
out/mirch examples/filter.mi --experiment charge --trace rise.raw
out/mirch examples/filter.mi --experiment charge --trace detail.npy \
  --trace-probe high --trace-probe charge_in --trace-window 1us 2us
```

Run `out/mirch plot rise.raw -o rise.html` for an
[offline plot](plot.md), or [export VCD](../tools/vcd.md)
to compare threshold crossings in GTKWave. In ngspice, `load rise.raw`
then `plot v(out)`.

In Python, memory-map just the rows you need or use the
[in-process library](../lib/README.md#in-memory-waveforms) to avoid a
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

## Sample a passive RC waveform

```sh
out/mirch run examples/spef/quiet.cir --trace glitch.npy --trace-points 3001 \
  --trace-probe bump --trace-probe neighbor --trace-window 10p 310p
out/mirch plot glitch.npy -o glitch.html
```

`--trace-points N` evaluates the continuous [extracted RC](spef.md)
solution at N evenly spaced times, including both endpoints. Use at
least two points and one `--trace-probe`. The window defaults to the
transient output start and stop. `--record` saves the point count.
The same option is available as [`points=` in Python](../lib/README.md#in-memory-waveforms).

In the example, five samples over the full nanosecond all fall below
120 mV. The receiver still crosses that threshold at 112.667 ps.
The scalar measurements use the continuous solution even when the
saved grid misses a pulse. Use the reported peak time to pick a
smaller window.

This option requires a circuit and measurements supported by the
extracted solvers. You can [record signed resistor and pad currents](spef.md#follow-the-current)
alongside receiver voltages. The grid buffers up to 16,777,216 values including time.
Ineligible cases and timestamps too close to distinguish fail before
creating a file. Omit `--trace-points` and `--extract` to save the
ordinary accepted steps.

## Trace conventions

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

See the [round-trip checks](../tests/trace/README.md) for file compatibility and throughput.
