# How much work does a Bode plot need?

The [eight-transistor amplifier](amplifier.cir) uses two stages, Miller
compensation, a current mirror and resistive feedback. The DC output is
about 800 mV. An AC input of 1 V gives a low-frequency output of 1.998 V.
Do all 451 frequencies from 1 Hz to 1 GHz need their own bias solve?

Request [one grid or adaptive spot frequencies](../../docs/stream.md#sweep-a-frequency).
For example, `out/mirch run bench/ac/amplifier.cir --ac dec 50 1 1G`
uses one request for all 451 points.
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
on every row without `--reuse`. The scalar reuse and optional baseline
runs use `--reuse` with `f=...` and a frozen snapshot per circuit.
The grid run sends one row per circuit. It requires exactly one bias
linearization each time. ngspice runs once per circuit
with `.ac dec 50 1 1G` and writes 17-digit magnitude and phase. The topology
script sweeps the original design, adds a 12 Ω series connection to a 4 pF
pad, then sweeps the original again. At 10 MHz the magnitude moves from
1.92547 V to 2.01946 V and back. The driver requires a change over 10 mV
and checks every restored point.

## One request for all 451 frequencies

With DC bias reuse in the scalar stream, the remaining question is how
much time a regular grid saves in the host and solver. Seven alternating
trials with warm files on Linux, Python 3.12.3, GCC 13.3, `-O3 -g`,
mixed model build. The baseline was `47fcc29`. The grid and scalar
controls used the first grid implementation. For the test command above, substitute
`--mirch out/mirch --runs 7` and supply the baseline executable.
Values are median full-script milliseconds, with ranges for the 451-point
case and peak child memory including the inherited Python footprint.

| Engine | Cold | 451 points | 451 range | 451 work | Edit and undo | Peak KiB |
|---|---:|---:|---:|---:|---:|---:|
| Baseline scalar reuse | 23.87 | 33.29 | 31.30–37.36 | 10.91 | 54.68 | 13,056 |
| Fresh binding | 23.15 | 109.58 | 105.11–116.66 | 87.67 | 289.91 | 13,056 |
| Scalar reuse | 23.52 | 37.21 | 33.02–39.79 | 12.66 | 59.01 | 13,056 |
| Native grid | 23.63 | 31.91 | 29.58–33.84 | 8.96 | 47.54 | 12,800 |
| ngspice 47 | 26.96 | 29.04 | 27.18–37.67 | 7.27 | 46.94 | 13,312 |

No failures. The grid performed 11 Newton iterations for all 451 points,
the same as scalar reuse. Both solved 451 frequency systems. The grid
saved 5.3 ms against scalar reuse on this build. The baseline scalar
and ngspice wall ranges overlap the grid results. There is little room
to infer a general speed ranking from these short, concurrent runs.

The grid differed from ngspice by at most 3.45e−13 V and 2.96e−11°
on the three circuits. The load edit moved the 10 MHz phase from
−19.075° to −20.488° and undo restored every sample exactly.
These engines share related compact model code. The independent
[analytical tests](../../tests/ac_band/check.py) check a saturated MOS
stage against `−gm R / (1+jωRC)` and put an undamped LC tank exactly
on a grid point. At resonance an ideal current drive has no finite voltage
solution. The expected result is a failed point with its valid prefix.

## Earlier scalar reuse experiment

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

[Can one resistor rescue a quiet wire?](neighbor.md) Try 256 loads on
a pair of wires with the offline core. A second 12 kΩ resistor saves
94 choices at 1 kHz. Double the frequency and all 94 fail.

Run `python3 bench/ac/bus.py` to try the
[RC mesh solver](../../tests/ac/README.md#coupled-rc-networks).
The script uses only the core build and the Python standard library.

A 1 V AC source drives the first of eight parallel wires. The other
drivers hold 0 V. Each wire carries 1 kΩ and 1 nF distributed equally
over 512 sections. Adjacent wires share 0.5 nF distributed the same way.
Measure both far-end voltages on the outermost wires and the currents
entering their sources. At 10 Hz the quiet wire should see almost nothing.
Add 330 Ω bridges between the wires and their mirror images at section 170.
Its voltage rises to **334 mV**. Remove the bridges and check exact replay.

The independent calculation in [bus.py](bus.py) uses transverse cosine
modes. Mode k has capacitance per section multiplied by
`2 − cos(kπ / lanes)`. Reflection preserves even modes and negates odd
modes, so the bridges add a shunt conductance of 2/330 S only to odd
modes. A closed-form power of the two-by-two transmission matrix carries
each mode along a wire. Mirch receives ordinary resistors and capacitors.
An [asymmetric chord test](../../tests/ac/check.py) also breaks this
symmetry and uses the general solver as a cross-check.

Supply any of the optional comparisons below. Use `--baseline` for a
previous executable with the same build flags and frequency reuse.
Leave out `--output` to print just summaries.

```sh
python3 bench/ac/bus.py --baseline /path/to/earlier/mirch \
  --ngspice out/references/bin/ngspice-47 \
  --xyce out/references/bin/Xyce-7.10.0 --output out/bus.jsonl
```

Three alternating trials on a shared Linux x86-64 host, GCC 13.3
Makefile defaults, Python 3.12. Median wall milliseconds, with ranges
for the 113-point sweep. The timer includes a fresh Python interpreter,
generation, process startup, reading the results and returning them to
the parent. The independent calculation runs outside the timer.
Frequencies span 10 Hz to 100 MHz, 16 intervals per decade.
Mirch uses one stream with a new binding for each circuit. The reference
engines use one process per circuit. Peak child RSS in KiB includes pages
inherited from the script.

| Solver | Cold | Sweep | Sweep range | Add and undo, 339 points | Peak KiB |
|---|---:|---:|---:|---:|---:|
| Mirch with RC mesh, prototype | 47.2 | 122.2 | 115.0–136.8 | 290.1 | 16,844 |
| Mirch before RC mesh, source tree of `5691704` | 66.7 | 588.3 | 588.0–670.3 | 1786.5 | 30,456 |
| ngspice 47 KLU | 105.5 | 174.1 | 166.8–176.9 | 438.2 | 88,584 |
| Xyce 7.10.0 serial | 228.0 | 680.6 | 680.1–730.2 | 1949.3 | 109,340 |

All 36 runs passed. Worst complex errors over all engines were 24.9 pV
and 50 fA against absolute limits of 100 nV and 100 pA. On the mesh path
they were below 6.7 fV and 20 aA. The cosine sum can itself lose tiny
values through cancellation. These checks say little about relative error
in the quiet signal near zero. They also do not establish an advantage on
a long sweep dominated by factorization instead of startup.

**Width matters.** A separate trial with `--lanes 32 --sections 128`
had the same number of sections. The mesh reduction reached its fill
limit and declined. The 113-point sweep took 1915 ms with fallback,
1841 ms before the change and 324 ms in ngspice. This single observation
motivates better ordering and a cheaper way to reconstruct differences
in wide networks.

## Is the grid fine enough?

Run `python3 bench/ac/bode.py out/mirch` for an optional
[bandwidth measurement](../../tests/ac_band/README.md) check. It
reuses one binding for 64 series RLC filters with resonances between
1 kHz and 1 MHz and Q between 0.2 and 40. The voltage across the resistor
reaches half power twice. The separation is exactly R/(2πL) and the
phase at the upper edge is −45°. A second oracle evaluates the magnitude of the
transfer function only at the sampled frequencies and linearly
interpolates the magnitude to locate each half-power point.

On `fde644a` all 384,192 frequency solves succeeded. With 200 points
per decade, both the automatic and generic paths agreed with the
sampled crossing frequencies to within 5×10⁻¹⁶ relative error, yet the
worst bandwidth error against the continuous circuit was **3.44%**.
At 800 points per decade that error fell to 0.266% and the worst phase
error fell from 1.77° to 0.0793°. Agreement on a common grid can hide
a design error. Refine before using the bandwidth to select parts.

To try the same measurement syntax on the closed-loop amplifier, replace
its scalar AC request and two probes. The measured phase is the output
phase at unity amplitude. Use `mirch stb` for a loop-gain experiment.

```sh
sed '/^\.ac /,$d' bench/ac/amplifier.cir > out/amp-bode.cir
cat >> out/amp-bode.cir <<'SPICE'
.ac dec 200 1 1G
.measure ac peak max vdb(out)
.measure ac unity when vdb(out)=0 fall=1
.measure ac lag find vp(out) when vdb(out)=0 fall=1
.end
SPICE
out/mirch run out/amp-bode.cir
```

With BSIM4 enabled, this gave 6.0125 dB peak, 67.384 MHz unity and
−89.238° there with one bias linearization.
