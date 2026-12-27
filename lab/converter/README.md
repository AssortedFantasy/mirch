# A billion periods of a sampled-feedback buck

A fixed-schematic [power conversion experiment](../../docs/research/power.md).
How much work buys the droop, worst ripple, recovery time, switch loss and
a few requested cycles? This is a separate C++20 lab. It does not exercise
Mirch netlist parsing, generic device dispatch or its general transient solver.

```sh
mkdir -p out
g++ -std=c++20 -O3 -Wall -Wextra -Werror lab/converter/converter.cpp -o out/converter
out/converter
out/converter --cycles 1000000000 --connect 400000000 --release 600000000 \
  --sample 500000001 --sample 599999999 --sample 600000000
python3 lab/converter/check.py out/converter
python3 lab/converter/check.py out/converter --full --report out/converter.json
g++ -std=c++20 -O3 -Wall -Wextra -Werror lab/converter/edges.cpp -o out/edges
out/edges
```

The default run lasts 10 ms. The extra 2.4 Ω load connects at 4 ms plus
801 ns and disconnects exactly 2 ms later. Use `--offset-ns 817.2758357706726`
for the second schedule. We froze the connection at 1 ns after the first
edit cycle's falling command from the 1,024-interval reference, keeping the
same 2 ms duration. All methods receive the same input times.

Cycle numbers start at zero. Each of the three spans excludes the two
partial-load cycles. The global extrema and energies include those cycles.
`recovery_cycle` is the first of 20 consecutive full cycles whose means all
lie within 1% of 4.8 V. It is null if the run ends without such a window.
On both schedules recovery starts at 301, 2074 and 3118. This test permits
a later departure from the band. `ripple_V` is the largest within-period
peak-to-peak excursion, including the load response. `--sample` accepts
increasing zero-based indices. For full CSV traces use `--method direct`
or `--method reference` with `--trace out/cycles.csv`.

## Model boundary

* The initial state is 1.711895419 A, 4.799107002 V and duty 0.4. Use
  `--initial A V DUTY` to change it. A 12 V supply drives the 10 µH inductor
  through a complementary MOS pair. The winding resistance is 20 mΩ.
  Output capacitance is 22 µF. The baseline load is 2.4 Ω.
* The [model cards](../../examples/converter/connect.cir) use Level 1,
  W/L = 1000, KP = 4 mA/V², thresholds ±2 V, zero body effect and channel
  modulation. Two explicit body diodes use IS = 1 pA, N = 1 at 27 °C.
  The external cards set intrinsic MOS junction IS to 1e-30 A. There is
  no Cgd, Coss, reverse recovery or magnetic saturation. The switching
  node is algebraic. This intentionally abrupt model tests edge handling.
* In a 2 µs period the high-side PMOS turns on at zero and starts to
  turn off at duty × 2 µs. Each gate pin slews 12 V in 2 ns relative to
  its own source. A 20 ns all-off window follows each turn-off ramp.
  The NMOS starts to turn off at 1978 ns.
* Duty updates at every boundary by `gain × (4.8 − mean V)`, clamped to
  0.1–0.8. Default gain is 0.0002. Optional `--dither D` adds +D and −D
  on alternate updates before clipping. Dither supplies a known period-two
  challenge. No claim of spontaneous bifurcation detection is intended.
* Gate drives prescribe the pin waveform at 100 pF Cgs per device. A 1 Ω
  drive resistance requires a source waveform shifted from the pin by
  `R × C × dV/dt`. Gate charge returns to its starting value each cycle.
  The two supplies deliver a net 0.00288 µJ per period, exactly the four
  ramp resistor losses. The external decks prescribe pin voltages directly
  and use the same separate gate-energy calculation.
* `switch_uJ` integrates the whole pair's channel and diode losses,
  `12 × Irail − Vsw × IL`, over both holds and transitions. The balance
  subtracts winding, load, switch and gate dissipation and changes in
  stored L/C energy from rail and gate supply energies. On the default
  jump run the residual is −0.06576 µJ on 117,868 µJ of rail energy.
* We require continuous conduction. A sampled current outside 0.1–7 A,
  failed KCL solve, invalid schedule or one million resolved visits fails
  the process with a diagnostic. A failed solve produces no summary.
  The visit guard limits explicit runs even though a successful jump can
  reach 10¹² periods.

## Remove two different costs

[reference.hpp](reference.hpp) resolves instantaneous KCL at every RK4
stage by bracketed Newton, with signed channel reversal and both diodes.
A grid point always lands on each gate corner and load edit. `--steps N`
subdivides the high-side ramps into N, the low-side ramps and long holds
into max(8, floor(N/4)), and each dead time into four. N defaults to 256
in reference mode. The grid samples extrema.

[plant.hpp](plant.hpp) integrates over gate voltage for the two 2 ns ramps
at a frozen entering current. The PMOS formula splits at the saturation
current equaling the load current. For the reverse NMOS, change variables
to y = −Vsw and integrate inverse gate voltage versus y. This avoids
tracking a narrow body-diode crossover in time. It approximates a small
exponential integral by its first five asymptotic terms above 12 and drops
it below. [edges.cpp](edges.cpp) cross-checks both laws against independent
KCL quadrature from 0.1 to 7 A. The worst absolute error at 101 currents
was 2.89e-8 in average volts or amperes. Quadrature refinement changed
the averages by less than 1e-9.

The tank uses a midpoint update over each ramp and one RK4 step per hold.
A cubic Hermite interpolant supplies interior voltage extrema on holds.
The two edited periods always use the instantaneous KCL path with N = 64
by default. `--steps` controls this edit resolution in direct and jump
modes. `--method direct` visits every period with these rules.

[jump.hpp](jump.hpp) works with the map F of **two** periods on state
`(IL, Vout, 12 × duty)`. It resolves the recovery window first, solves
F(r) = r by Newton and estimates the Jacobian J by central differences.
For an isolated positive real dominant multiplier q with eigenvector w,
it fits an invariant curve X(a) = r + wa + za² by matching
F(X(a)) = X(qa) through second order. The quadratic coefficient solves

```text
(q² I − J) z = D²F(r)[w,w] / 2
```

Each jump matches the initial duty on this curve. It checks entry error,
five sampled invariance defects, Jacobian variation, attraction using
powers through J⁵¹², and quadratic response fits at two held-out points.
The `projected_error` field is a sampled state-error estimate in the
scaled coordinates. The estimate assumes the local linearization and
sampled defects remain representative. It is **not a rigorous bound**.
Rejected trials never mutate the accepted state. After a transient rejection
the solver advances 32 periods and retries on the shorter remainder.
Clipping, failed trial solves or an unsupported spectrum disable jumping
for the span. Two final phases always run directly, exposing terminal
current and duty differences.

Quadratic losses sum by geometric series. A voltage extremum needs the
endpoints and pair indices bracketing the fitted vertex. Sparse requests
reconstruct the specified pair on the curve and resolve the requested
phase. Jumps end before each disturbance. Trial cycles, differencing,
rejection and probe work all count toward `visits`. `skipped` counts
the physical span replaced. The counters need not add to the horizon.

## Challenge the result

[check.py](check.py) tests off-grid edits, no recovery, invalid requests,
sparse observations, dither and a stretched dwell. The default jump
rejects 24 attempts, accepts three, replaces 3,672 periods and spends
1,608 cycle evaluations. The same visit count answered the billion-period
request without probes. Stretching the settled 100,000-period control
to a billion preserved extrema and terminal state within 1e-8 in V or A,
with matching relative recovery timing. This is a consistency test.
The billion-period trajectory has no full explicit gold run.

* Gain zero produces no recovery. Gain 0.002 fails the spectral check,
  taking 5,126 visits for 5,000 periods. Higher gain 0.006 leaves the
  continuous-conduction range. Approaches requiring convergence to a
  single slow servo mode lose on these cases.
* `--dither .01 --connect 2001 --release 3001` leaves about 12 mA
  between final phases. Both phases survive the jump. The alternating
  case matches recovery and stays within 14 µV of the 256-grid voltage
  measurements.
* With `--full`, changing 512 to 1,024 high-side intervals on both
  schedules moved voltage summaries at most 7.24 µV and worst ripple
  0.169 µV. Jump versus 1,024 agreed exactly on every recovery, with
  at most 8.13 µV voltage error, 1.16 µV ripple error and 0.00525%
  relative switch-energy error. On all 10,000 corresponding direct
  periods, the largest peak, mean and ripple errors were respectively
  13.52, 12.80 and 1.27 µV.
* Requesting all 5,000 samples on both schedules changed no summary.
  The reconstructed states differed from direct by at most 6.90 µA
  and 5.45 µV. Each probe starts from its projected state, so the next
  probe can differ from the previous endpoint by up to 3.79 µA and
  5.45 µV here. Use the direct CSV trace for continuous state history.

### When 1 ns moves the recovery window by 103 cycles

Can we enable another load as soon as we see 20 good cycles? Try a gain
near the point where a damped swing just touches the lower limit. After
building as above, move both load edits by 1 ns, keeping their separation
at 300 periods.

```sh
for t in 797 798; do
  out/converter --gain .0001753 --release 2300 --cycles 2302 \
    --offset-ns "$t" --sample 2094 --sample 2095
done
```

Look at `spans[1].recovery_cycle` and the two `mean_V` samples. At both
offsets, cycles 2075–2093 give 19 consecutive means inside 4.752–4.848 V.

| Offset | Mean at 2094 (jump) | Mean at 2095 (jump) | First 20-cycle window starts | Last mean outside the band before release |
| ---: | ---: | ---: | ---: | ---: |
| 797 ns | 4.751999531 V | 4.748364 V | 2178 | 2177 |
| 798 ns | 4.752001387 V | 4.748366 V | 2075 | 2177 |

The two means at cycle 2094 differ by less than 2 µV. At 798 ns
that cycle completes the window, then the very next cycle misses by over 3 mV.
The reported start moves 206 µs earlier. If a design needs every
remaining full loaded cycle in band, **both** runs first meet that
condition at 2178. The load is released in cycle 2300.

[check.py](check.py) scans all 299 full loaded cycles independently of
the reported window for direct and jump. `--full` repeats the check with
the instantaneous KCL reference at 1,024 subdivisions. On this fixture
the reference at 256 reports 2178 twice. Doubling from 512 through 8,192
gave the two distinct starts at every grid. This is a sensitivity test,
with no certified voltage error bound. The shift also disappears with
`C = 20` µF in [plant.hpp](plant.hpp). Rebuilding with that single change
gave 2186 for both offsets in jump and the 512-grid reference.

## Independent simulators

Point `NGSPICE` and `XYCE` at the installed executables. The Python
drivers use the standard library. Timing and RSS probes use Linux GNU time.

```sh
python3 lab/converter/replay.py out/converter --ngspice "$NGSPICE" --xyce "$XYCE" \
  --export out/replay >out/replay.jsonl
python3 lab/converter/feedback.py "$NGSPICE" out/converter.json --knots 40
python3 lab/converter/feedback.py "$NGSPICE" out/converter.json --knots 40 --frozen
python3 lab/converter/xyce_feedback.py "$XYCE" out/converter.json
python3 lab/converter/xyce_feedback.py "$XYCE" out/converter.json --frozen
```

The replay freezes the independent reference state and duty on cycle 0
and on the three periods around each edit. It checks absolute stop times
before scoring. The decks use a symmetric 1 ps linear load conductance
ramp centered at each nominal step. With 20 ps maximum steps on the
801 ns case, ngspice 47 and Xyce 7.10.0 stayed within 1.22 µV in output,
14.7 µA in current and 0.083% in switch energy. Default Xyce time control
stopped around 0.49 ns as the saturated PMOS released the low diode.
The replay sets ERROPTION=1 and checks 40 and 20 ps grids.

[feedback.py](feedback.py) instead runs a complete 5,000-period controller
inside ngspice. The power-stage states across periods are the inductor
current and output voltage. The gates start and end at zero charge. The
control script transfers both states, integrates mean voltage and losses,
and computes the next PWL commands from its own results. It uses numeric
vectors to avoid six-digit rounding in command substitution. Collinear
PWL knots refine each ramp with a 5 ns maximum hold step. Across both
schedules 20 intervals gave at most 112 µV voltage, 6.04 µV ripple and
0.0222% switch-energy error against the 1,024-grid reference. At 40
intervals these fell to 27.6 µV, 2.29 µV and 0.00462%. Recovery agreed
on both grids. A continuous clocked behavioral-source attempt stalled
at the first PMOS turn-off. Period restarts avoid that numerical difficulty.

[xyce_feedback.py](xyce_feedback.py) drives Xyce 7.10.0 from Python.
It launches a fresh process for every period, checks the accepted time
grid, integrates rail, switch, winding and load powers by trapezoids,
then generates the next deck from the carried state. Xyce reports
uninitialized voltages at time zero under UIC. The integration uses
the supplied capacitor voltage and inductor current there. With ten
intervals per gate ramp and an 8 ns maximum step, both schedules matched
all recovery cycles. Worst discrepancies were 77.1 µV in output voltage,
5.71 µV in ripple and 0.0159% in switch losses. Absolute residuals were
under 0.001 µJ. Budget several minutes per schedule for the 5,000
separate launches. This process arrangement prioritizes independent
state transfer and checks over simulator performance.

## Cost at the target error

```sh
taskset -c 11 python3 lab/converter/check.py out/converter --bench 7 --report out/timing.json
```

The Linux run below used one logical CPU on a shared Ryzen 9 7950X,
GCC 13.3 with the flags above, Python 3.12 and warm file caches.
The timed boundary starts before launching GNU time and a POSIX script
that generates arguments and execs a fresh native process. It ends after
consuming the JSON summary. It includes all trial, replay and correction
work. Compilation, the parent Python harness startup, generating the
reference and scoring lie outside the clock. Peak reported process RSS
was 4,096 KiB. The report retains individual measurements, full-precision
answers, source hashes and the command template.

| Scenario | Jump, ms | Direct, ms | Instantaneous KCL, ms |
|---|---:|---:|---:|
| 5,000 cycles, 801 ns | 8.14 (5.22–10.80) | 12.94 (11.70–14.12) | 209.96 (205.75–235.78) |
| 5,000 cycles, frozen | 8.01 (6.58–10.49) | 13.15 (11.78–14.95) | 209.18 (205.55–211.08) |
| 100,000 cycles, 801 ns | 6.76 (5.74–9.03) | 163.57 (161.46–166.00) | not run |

Medians with observed ranges over seven interleaved repetitions.
The KCL column uses the fastest passing setting over N = 1 through 8,
16 and 32. N = 4 passed both schedules with worst normalized error 0.976.
N = 5, 6 and 7 failed. The abrupt crossover makes point sampling
nonmonotone. Jump's worst score was 0.0231. A score of one means the
largest error reached one cycle, 1 mV voltage, 50 µV ripple or 1% loss.
The 100,000-cycle comparison uses the direct result as its own reference
and measures only the extra jump error.

Most of the gain at 5,000 periods came from integrated gate transitions.
Skipping alone reduced median time by roughly 1.6× there and 24× on
the longer script. Absolute time varied with host load. An earlier
pinned run before adding the step metadata took 5.28, 7.26 and 117 ms
respectively on the first scenario. The explicit KCL implementation
favors transparency over speed. These figures compare three numerical
paths in this experiment. External simulator runs above test correctness.
