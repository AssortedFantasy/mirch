# Driven harmonic balance

Use `.hb` to ask for **complex steady-state conversion products** without
integrating the startup transient. The [resonator](resonator.cir) has Q = 10,000.
After 1,000 cycles its free response envelope still has 73% of its original
amplitude even though the change over one cycle is below 0.001. Two linear
systems, at DC and the fundamental, give unit resonant voltage gain and 10 kV
peak across the capacitor. The [mixer](switch.cir) needs nonlinear balance.

```text
Vrf in 0 tone(0 10m 101Meg 30)
Vlo lo 0 tone(0.45 0.4 100Meg -60)
M1 in lo out 0 nsw w=10u l=1u
.model nsw nmos (level=1 vto=0.45 kp=500u lambda=0.04)
R1 out 0 1k
C1 out 0 159.15494309189535p
.hb freq=100Meg harmonics=7 freq2=101Meg harmonics2=2
.measure if_real v(out) real k=-1 l=1
.measure if_imag v(out) imag k=-1 l=1
.measure spur v(out) mag k=3 l=-1
.end
```

* `tone(offset amplitude Hz degrees)` drives a cosine in volts or amps.
  `mix(amplitude RF_Hz RF_deg LO_Hz LO_deg gain)` drives the product of
  the RF cosine and tanh(gain × LO cosine). Zero gain selects the plain
  cosine product. The [product deck](mixer.cir) uses this built-in source.
  Independent DC sources work too. Use exact axis frequencies for drives.
* Omit both `freq2` and `harmonics2` for one tone. The signed indices
  select k × freq + l × freq2, each defaulting to zero. Return DC directly
  and other modes as **peak** phasors with exp(+jωt). Choose `real`, `imag`,
  `mag` or `phase` in degrees for a voltage, voltage difference or branch
  current. Reversing both indices conjugates the result.
* `samples` sets a minimum quadrature grid on each driven axis. Grid
  sizes round up to powers of two. Raise `harmonics` independently of
  `samples`. Keep refining orders until the requested results stabilize.
  `rtol` defaults to 1e-5. Newton targets a maximum per-coefficient
  residual and correction of 1e-4 × rtol in [local units](#current-scales).
  A doubled grid may leave up to eight times these tolerances, using the
  last Jacobian to estimate the correction. This tests quadrature on the
  retained modes. Omitted modes can still affect a spur.

## How the computation scales

Each independent phase has its own Fourier axis. Moving the RF from
101 MHz to 100.01 MHz changes the common period from 1 µs to 100 µs.
Both runs of the MOS example took **81,920 nonlinear phase samples** at
orders (7, 2). The number of grid points depends on the waveform.

* The linear path solves G + jωC at each retained signed frequency.
  For the ideal clipped product the LO series is computed independently
  on successive midpoint grids. The RLC and controlled linear devices
  use the simulator's ordinary stamps. The solver checks terminal currents
  independently and retains a second floating-point component for tiny
  differential voltages. A 1 pΩ link feeding 1 MΩ at 1 V needs this
  correction to recover a 1 aV drop and a 1 µA source current.
* The nonlinear path starts with the linearized response to the full
  drive at the mean-drive operating point. If this overbiases a junction
  and the solve fails, Mirch retries from the operating point with damping
  from the first step. It compensates linear sums and state updates, then
  evaluates currents F, charges Q and their analytic derivatives using
  the same device implementations as transient analysis. Each output
  mode h uses F[h] + jω[h]Q[h]. A Jacobian block couples h to m through
  slope coefficients at h−m and h+m. Damped Newton can reuse a previous
  grid's factorization while the physical residual contracts. The fine
  FFT also yields both single-axis refinement tests by folding its
  Nyquist images. This cut the switch from 143,872 to 81,920 sample
  evaluations and from 12 to 3 factorizations.
* Large linear interiors can be eliminated before nonlinear iteration.
  For interior rows Cx + Dy = d, store D⁻¹d and −D⁻¹C per frequency,
  then recover y from the solved terminal voltages x. Check recovery
  against the original equations. The test splits a resistor into 2,048
  sections and probes an interior tap with an added AC current and load.
  All 154,050 real coefficients reduce to 300 for the coupled solve.
  The full and reduced answers agree to 1e-12 in volts or amps.

[A missed pulse](cutoff.cir) shows why agreement between grids is
insufficient. A gate with 1 mV peak overdrive conducts for about 8.1°
per cycle. Phasing the crest midway between the initial sample points
made both 16- and 32-point rules return exactly zero for a 6.003 nA
mean current. For a level-1 MOS with constant threshold and no sampled
conduction, Mirch bounds the peak overdrive from the harmonic amplitudes
and the interpolation error on each phase axis. A possible missed
excursion forces refinement. The NMOS and PMOS fixtures agree with an
analytic integral to within 0.1 pA. This check covers wholly missed
conduction in that model only. Shorter pulses alongside broader ones
and more complex device models still need external refinement checks.

## Time-invariant device laws

The [mixed example](physics.cir) drives three devices at 1 kHz. A 2 mA
peak sinusoid drives a saturating coil. Multiplying each flux harmonic by
jω gives 70.242 mV quadrature at the fundamental and −35.577 mV at the
third harmonic. A 1 µV drive near 100 mV bias modulates a heated diode.
Its thermal state follows the power balance with a 160 µs time constant
before accounting for electrical feedback. A third source drives a
transistor with a fixed drain potential.

The [check](check.py) integrates the coil flux and transistor current over
phase and compares the thermal response with the small-signal limit.
Adding a 19-section drain shunt forces passive reduction and renumbers
the retained unknowns. Both paths include the coil branch current and
the private junction rise. A capacitor with a prescribed nonperiodic
ramp still requires transient analysis.

## Current scales

A gate swing can turn on a transistor whose small-signal conductance
was zero. The first linearized response can then raise the KCL error
before the supply current catches up. On the [current-scale test](check.py),
the original line search took 113 backtracks at `kp=.89` and exhausted
40 iterations at `kp=89`. At `kp=8.9e-16` it accepted zero current.

Voltage constraints and corrections use 1 V as their unit. KCL uses
1 mA except at nonlinear terminals with a linear connection or independent
current drive. At a junction of nonlinear devices alone, the net current
is the residual itself and cannot supply a reference. For connected
terminals let P be the largest magnitude among the retained two-sided
coefficients of the nonlinear terminal current and the applied drive.
For P > 0, clamp the 1 mA unit to the interval [P, 1000 P]. This keeps
the doubled-grid KCL tolerance at most 0.8 × rtol × P even for weak
currents. A branch correction uses the larger of 1 mA and that branch's
largest coefficient. The line search keeps the units fixed while comparing
steps. A spur far below the largest mode on the same terminal can still
require tighter tolerances.

The regression integrates the square-law current over its conducting arc
and checks DC and all four complex harmonics. At `kp=89` the DC result
is −0.38897833303 A and the fundamental magnitude is 0.71849242884 A.
Scaling the transconductance parameter and the load conductance together
leaves the 0.143698486 V drain fundamental unchanged. The narrow pulse
test now needs 98,240 samples at `rtol=1e-7` instead of 12,224. The
refinement budget allows 12 grids, subject to the memory limits below.

**Limits.** This is a driven finite Fourier projection. Stability,
subharmonics, autonomous oscillation and noise require separate analysis.
Coincident or unresolved frequencies within the retained rectangle are
rejected. High-order aliases from outside that rectangle can remain in
commensurate-tone problems. The solver rejects line and cascade elements.
At most 16,383 signed modes and two million real coefficients are allowed.
The nonlinear coupled system is limited to 2,048 real coefficients after
reduction and 128 distinct nonlinear terminals, with further allocation
limits for dense derivative blocks, passive recovery and FFTs. Sharp
nonlinearities can exhaust refinement. Treat a failed solve as missing
data. Check close decisions with a larger basis and an independent
transient. The test suite also checks adjacent settled cycles after an
820 Ω load edit and the bipolar amplifier's small-signal limit.

## Replay

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
make
out/mirch tests/rf/switch.cir
python3 tests/rf/check.py out/mirch
refs=out/references/bin
python3 tests/rf/compare.py --xyce "$refs/Xyce-7.10.0" --ngspice "$refs/ngspice-47" \
    --repeat 5 --refine >out/rf-score.jsonl
python3 tests/rf/compare.py --xyce "$refs/Xyce-7.10.0" --ngspice "$refs/ngspice-47" \
    --repeat 3 --cases near near-switch product sweep edit >out/rf-edits.jsonl
python3 tests/rf/compare.py --xyce "$refs/Xyce-7.10.0" --ngspice "$refs/ngspice-47" \
    --rss --cases mixer switch near near-switch >out/rf-memory.jsonl
```

## Measured error and time

The [periodic exercise](../../docs/research/periodic.md) budgets 1 µV
complex error at the difference frequency and 0.1 µV at the third-LO
sideband. [Independent references](reference.py) use 65,536 midpoint
samples and the analytic RC transfer for the clipped source, or scalar
RK4 from zero energy and direct complex quadrature on the last complete
period for the bidirectional level-1 MOS switch. The latter uses 160,000
samples per 1 µs period. Doubling from 80,000 changes the IF by less
than 0.2 nV. Differences below reference resolution do not establish
additional accuracy.

Each timed case includes generating the deck, starting a fresh process,
solving, reading results and scoring. The independent oracle is outside
the timer. Runs interleave engines with one BLAS thread. The comparison
uses native Xyce HB with rectangular truncation and a check of the RF
probe's normalization. ngspice uses 3 µs of startup, 6 µs for the 2 kΩ
sweep, then one coherent period of interpolated output. The product is
a built-in Mirch source and an equivalent behavioral expression of two
sinusoidal sources in both external decks. The MOS case uses a transistor
in all engines. These are local measurements at the tested settings.

| Circuit and engine | Orders or step/output ps | Median ms (range) | IF error nV | Spur error nV | Passed |
|---|---|---:|---:|---:|---:|
| Clipped product, Mirch | 5,1 | 1.51 (1.49–2.33) | <0.001 | <0.001 | 5/5 |
| Xyce 7.10.0 | 5,1 | 44.58 (43.37–46.25) | 360300 | 3062 | 0/5 |
| Xyce | 32,1 | 89.05 (87.12–89.97) | 14178 | 84.6 | 0/5 |
| Xyce | 64,1 | 319.73 (314.54–323.82) | 152.3 | 1.15 | 5/5 |
| ngspice 47 | 100/100 | 80.69 (79.96–82.07) | 1523 | 30.2 | 0/5 |
| ngspice | 25/100 | 280.51 (273.21–283.86) | 0.70 | 2.01 | 5/5 |
| ngspice | 25/25 | 284.44 (278.58–286.90) | 0.70 | 2.00 | 5/5 |
| MOS, Mirch | 5,1 rtol=.001 | 6.13 (6.04–6.71) | 54.9 | 0.558 | 5/5 |
| Mirch | 7,2 | 26.72 (26.06–30.76) | 0.548 | 0.0052 | 5/5 |
| Xyce | 7,2 | 54.95 (51.30–55.81) | 28182 | 17.8 | 0/5 |
| Xyce | 40,2 | 369.55 (364.08–373.82) | 1140 | 8.74 | 0/5 |
| Xyce | 64,2 | 1532.08 (1509.50–1558.88) | 109.0 | 2.22 | 5/5 |
| ngspice | 100/100 | 69.37 (69.16–69.85) | 101.2 | 5.45 | 5/5 |
| ngspice | 25/100 | 222.01 (218.28–225.20) | 2.90 | 0.525 | 5/5 |
| ngspice | 25/25 | 232.19 (225.90–233.75) | 2.91 | 0.526 | 5/5 |

Additional three-run medians in milliseconds use each engine's final
setting above. All passed. The 100.01 MHz MOS reference integrates two
100 µs periods at 25 ps. Halving the integration step from 50 ps changed
the IF by about 6 nV, small compared with its 1,000 nV budget.

| Edit | Mirch | Xyce | ngspice |
|---|---:|---:|---:|
| 100.01 MHz clipped source | 2.00 | 321.12 | 9544.75 |
| 100.01 MHz MOS | 29.01 | 1575.82 | 10896.59 |
| Plain cosine product | 1.74 | 335.71 | 271.54 |
| 2 kΩ series load | 1.81 | 328.65 | 482.30 |
| Added 2 kΩ shunt | 1.88 | 319.91 | 288.73 |

Separate GNU time trials gave peak resident memory of 11.5, 106.4 and
14.3 MiB for the 101 MHz MOS circuit in Mirch, Xyce and ngspice. At
100.01 MHz these became 11.8, 105.9 and 376.3 MiB. The ngspice run
stores one sampled period to form the two complex averages.

## Optional compact-device checks

With the [BSIM4](../../models/bsim4/README.md) and
[OSDI](../../models/osdi/README.md) builds available, compare each
terminal current to ngspice 47 on a 1 GHz, 100 mV peak gate drive.

```sh
python3 tests/rf/compact.py --bsim4 out/mirch-bsim4 --cmg out/mirch-osdi \
    --model out/bsimcmg.osdi --ngspice out/references/bin/ngspice-47
```

The script accepts either model family alone. BSIM4 exercises internal
gate, body and contact nodes. BSIM-CMG uses the same 111.2.1 OSDI
library in both simulators. These trials test terminal mapping, charge
and nonlinear solving with shared device equations. Physical model
accuracy requires separate evidence.

For both polarities and both models, compare DC plus the real and
imaginary parts of the first three harmonics at all four terminals.
All 112 scalar values agreed within 2 pA plus 20 ppm of the ngspice
value. The worst discrepancy used 9.88% of that budget. Raising the HB
order from 5 to 9 used at most 7.05%. Halving the maximum transient
and output steps from 0.5 ps to 0.25 ps used at most 29.62%.
