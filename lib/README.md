# Calling Mirch from a design loop

Use a [session](mirch.h) to send an array of component values to the
solver and receive measurements and a dense Jacobian in caller memory.
The source file, includes and selected experiment are frozen when the
session opens. Reopen it to read edits from disk. No subprocess or JSON
exchange occurs during evaluation.

## Build and check

From the repository root run

```sh
make -sj4 shared
make -sj4 check-shared
```

This runs a [C consumer](check.c) against the public header and
[Python probes](check.py) against the live library. No NumPy installation
is required. When present, NumPy also verifies that waveform slices
share memory and survive session close.

The shared library follows the model selection of the ordinary build.
Use `make -sj4 shared NATIVE=core` for the offline core or
`make -sj4 shared NATIVE=models` after [setting up the compact
models](../docs/models.md). For the latter run
`python3 lib/check.py out/models/bsimcmg.osdi` too. Use GNU Make and
the same toolchain as for the CLI. The targets are `out/libmirch.so`
on Linux and `out/libmirch.dylib` on macOS.

## Python

With `PYTHONPATH=python` and the library built in this checkout, try

```python
from mirch import NativeSession

with NativeSession("examples/filter.mi",
                   parameters={"dut.r": "Ohm", "dut.c": "F"},
                   outputs={"amplitude": "V", "lag": "deg"},
                   experiment="bandwidth") as f:
    y, jac = f.evaluate([1000., 1e-9])
    print(y[0], y[1], jac[0])  # 0.7071 V, -45 degrees, -353.55 µV/Ohm
```

The first argument also accepts a Python `mirch.Circuit`. Mirch reads it
once on opening, so later changes to the builder do not affect a solve.

The return buffers are `array('d')`. For NumPy views use
`numpy.frombuffer(y, dtype=numpy.float64)` and
`numpy.frombuffer(jac, dtype=numpy.float64).reshape(len(y), -1)`.
Supply a contiguous writable float64 vector to avoid copying inputs.
Keep it unchanged during each call. Buffers returned from earlier calls
remain valid after further evaluations and after closing the handle.
Use `library=PATH` for a separate build. Pass trusted OSDI paths
explicitly with `osdi=[PATH, ...]` even if the CLI has an installed
default. These libraries execute native code in the caller's process.

## In-memory waveforms

A crossing can be missing from a perfectly good transient. Plot the
underlying voltage and the charging current even when the 90% test
fails. The source returns a separate read-only buffer for every run.

```python
from mirch import NativeSession
import numpy as np

with NativeSession("examples/filter.mi", ["dut.r", "dut.c"],
                   ["high", "charge_in"], experiment="charge") as f:
    wave = f.trace([100_000., 1e-9], window=(0., 5e-6))

print(wave.columns, wave.units, wave.statuses)
time, voltage, current = np.asarray(wave.samples).T
print(time[-1], voltage[-1])  # 5 µs, about 48.77 mV
```

By default the columns contain accepted sample times, then the **signals** of
selected primitive observations. Pass their names in `probes`, for
example `probes=["high"]` for the high crossing of `v(out)` in
`examples/filter.mi`. Here the signal of a crossing is a
voltage and the signal of a charge integral is a current. `statuses`
describes the original scalar measurements over the full experiment.
By default a time window filters output samples only. The
trace follows the [ordinary transient trace](../docs/trace.md)
dispatch, which can use a different time grid from a sensitivity solve.

Choose `probes=["high"]` to override the session's output selection.
The default cap of one million rows can be changed with `max_rows=`.
Overflow or a failed solve raises `NativeError` and discards all samples.
A C caller owns a `mirch_wave` until `mirch_wave_free`. Python retains
the C++ allocation until the last view expires. NumPy is optional.
Use `wave.column("high")` for a zero-copy standard-library memoryview.

For a passive [extracted RC network](../docs/spef.md#find-the-glitch),
`points=N` gives an evenly spaced time axis including both window
endpoints. The solver samples the continuous solution directly.
Unsupported cases raise `NativeError`. Omit `points` to keep the
ordinary accepted steps. In C use `mirch_trace_grid` with the desired
row count as the final argument.

```python
with NativeSession("examples/spef/quiet.cir", [], ["bump", "neighbor"]) as f:
    wave = f.trace([], window=(10e-12, 310e-12), points=3001)

t, quiet, neighbor = np.asarray(wave.samples).T
print(t[quiet.argmax()] * 1e12, quiet.max() * 1e3)  # 149.1 ps, about 125 mV
```

## C

Include [mirch.h](mirch.h), link with `-Lout -lmirch` and ensure the
dynamic loader finds that same library at runtime. Check
`mirch_abi_version()` against `MIRCH_ABI_VERSION`. An open failure returns
a null handle. A failed `mirch_eval` leaves both user buffers untouched.
Check the status before reading them. Copy `mirch_error_code()` and
`mirch_error_message()` on the calling thread before the next operation.

## Interpretation and scope

- Select existing observations in an operating point, single-frequency
  AC analysis or transient. A missing event or unresolved derivative of
  a requested observation fails the evaluation. Reuse the session after
  correcting an edit. A new call starts with the full supplied vector.
- Preserve argument order. The Jacobian has one row per output, one
  column per parameter. Give checked `.mi` values in SI base units.
  Supply a sequence of names for SPICE parameters. Native `.param`
  values carry no unit declarations. For checked parameters and either
  dialect's outputs, pass sequences of names to infer units or mappings
  as above to assert them.
- The sensitivity path uses Mirch's [derivative
  semantics](../bench/gradients/README.md). Local derivatives hold event
  selection fixed. They need not describe a finite change across a bin
  or a different crossing. Compact geometry and some bias derivatives
  use numerical partials. A FinFET fin count slope is a continuous model
  slope. Verify whole-fin edits separately. General SPICE parameters can
  require five rebindings per column. Inspect `f.derivative_scope` after
  evaluation.
- Independent resistors, capacitors, inductors and MOS geometries can
  share an adjoint pass. Mirch checks the actual binding at each point.
  Tied fields, moving thresholds and coupled edits use separate
  directions. All columns must agree on the forward measurements.
- Use the values returned **with** the derivative when evaluating a
  loss. `jacobian=False` returns `(values, None)` and allows the ordinary
  forward dispatch, which can choose a different transient integrator.
- Use one handle per design. Independent calls are serialized inside a
  loaded library to protect compact model resources. Set `MIRCH_THREADS`
  before opening the first handle to cap compact-model threads, including
  the caller. For parallel work, start independent worker processes before
  loading the library. Avoid
  forking an active solver. The [stream client](../docs/stream.md)
  provides process isolation and is preferable for untrusted inputs.

## Does a parameter alias cost an extra solve?

[The ladder](ladder.py) places a voltage tap halfway down a string of 32
resistors. Out of a 1 V drive, the tap receives the bottom resistance
divided by the sum. The last run adds a 5 kΩ load in parallel with the
bottom half. Differentiate that parallel combination as well as the
divider ratio. Check every column at each new point.

```sh
python3 lib/ladder.py --pairs 9
# Also compare with an earlier build, saved under a distinct filename.
python3 lib/ladder.py --pairs 9 --baseline /path/to/older/libmirch.so
```

On a shared Linux x86-64 system with one pinned core, GCC 13.3 and core-only
libraries, the `.param` form gave the following medians in milliseconds.
Each trial includes deck generation, session opening, all edits, result
checks and closing. Python and filesystem caches are warm. Nine pairs
alternate order. Both builds use the same solver and adjoint. The change
allows direct aliases to share an adjoint just like physical device fields.

| Case | Separate columns at `ca91bfd` | Shared columns | Direct device fields after |
|---|---:|---:|---:|
| One point | 1.38 | 0.35 | 0.36 |
| 24 points | 26.43 | 2.01 | 1.67 |
| 24 points with load | 26.65 | 2.01 | 1.63 |

Maximum relative error across values and derivatives was below 2.5 × 10⁻¹⁴.
Small circuits with one observation favor this method. The result says
little about dense outputs or shared parameters in nonlinear models. Tying
one parameter to the source as well as a resistor changes the derivative
and disqualifies the shortcut. The [check](check.py) covers both bindings.
