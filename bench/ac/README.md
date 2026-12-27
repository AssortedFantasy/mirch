# How much work does a Bode plot need?

The [eight-transistor amplifier](amplifier.cir) uses two stages, Miller
compensation, a current mirror and resistive feedback. The DC output is
about 800 mV. An AC input of 1 V gives a low-frequency output of 1.998 V.
Do all 451 frequencies from 1 Hz to 1 GHz need their own bias solve?

[Pick the frequencies in the caller](../../docs/stream.md#sweep-a-frequency).
In a frozen binding Mirch can keep the operating-point derivatives and
reuse a matrix pattern, while refreshing the reactive coefficients and
checking each linear solve. Changing the load, bias, model, experiment or
topology starts a new sweep. No continuity or ordering of points is required.

## Reproduce

Use a [build with BSIM4](../../docs/models.md#build-the-example-once) and
[ngspice 47](../../docs/references.md). Run this from the repository root.
The optional `--baseline` argument takes a previous Mirch binary built
with the same models.

```sh
python3 bench/ac/sweep.py --mirch out/models/bin/solver \
    --ngspice out/references/bin/ngspice-47 --runs 9 \
    --output out/ac-results.jsonl
```

The [driver](sweep.py) alternates the order of engines. Each trial launches
a fresh Python interpreter and writes its input in a new directory.
`wall_ms` includes interpreter startup, generation, engine launch, model
setup, solving, result consumption and returning the observations to the
parent. `work_ms` times generation through consumption inside the interpreter.
Reference scoring is outside both clocks. A failed process, missing row, unit
error or out-of-budget observation fails the run. The optional new JSONL
file contains each observation, child resource usage and executable hashes.

Mirch uses one stream per script. The fresh-binding control names the deck
on every row without `--reuse`. The other Mirch runs use `--reuse` with
`f=...` and a frozen snapshot per circuit. ngspice runs once per circuit
with `.ac dec 50 1 1G` and writes 17-digit magnitude and phase. The topology
script sweeps the original design, adds a 12 Ω series connection to a 4 pF
pad, then sweeps the original again. At 10 MHz the magnitude moves from
1.92547 V to 2.01946 V and back. The driver requires a change over 10 mV
and checks every restored point.

## Measured results

Nine alternating trials with warm files, Python 3.12.3, GCC 13.3,
`-O3 -g0 -std=c++20`, mixed model build, BSIM4 4.8.3. Mirch solver
revision `de18228` compared with `a2e28a3`. Values are median full-script
milliseconds, with the 451-point range and in-interpreter median also shown.

| Engine | Cold, 1 Hz | 451 points | 451 range | 451 work | Edit and undo, 1,353 points |
|---|---:|---:|---:|---:|---:|
| Earlier Mirch reuse | 20.83 | 79.80 | 68.43–83.60 | 59.34 | 182.06 |
| Mirch fresh binding | 21.56 | 93.30 | 82.64–100.54 | 73.24 | 228.63 |
| Mirch reuse | 20.80 | 28.54 | 25.15–29.97 | 8.26 | 42.37 |
| ngspice 47 | 23.80 | 25.95 | 24.58–26.90 | 6.31 | 40.88 |

No failures. Peak child RSS reached 13,312 KiB across the runs, including
the inherited Python footprint. Newton iterations fell from 4,961 to 11
per grid and from 14,883 to 33 with the topology edit. The 451-point
script was 2.80 times faster than the previous Mirch reuse mode. The
ngspice median remained lower, with overlapping ranges.

At matching frequencies within 1e−12 relative, the budgets are 1e−7 V
and 1e−5 degrees of wrapped phase. Across all three grids the largest
differences from ngspice were 3.39e−13 V and 3.00e−11 degrees. Tightening
its `reltol=1e-10 abstol=1e-15 vntol=1e-12` by another decade left the
17-digit data unchanged. Against independent Mirch bindings the largest
differences were 3.56e−15 V and 1.85e−13 degrees. Both engines use
related BSIM4 code, so this checks assembly, bias and the sweep driver.
It cannot validate the underlying device law independently.

An experiment updating only reactive stamp values and marking the fixed
matrix slots saved about 0.1 ms in the solver on this grid. Full-script
timings overlapped and the changed dense refactorization broke exact replay
of a small checked RC example by one ulp. The simpler implementation keeps
the general guarded sparse refactorization. With one Newton solve per grid,
transporting and consuming hundreds of individual results now matters.

## Coupled wires

Run `python3 bench/ac/bus.py` to try the
[RC mesh solver](../../tests/ac/README.md#coupled-rc-networks).
The script uses only the core build and the Python standard library.
