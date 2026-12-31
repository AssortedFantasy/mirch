# Worst overlap of continuous launch times

An isolated aggressor is safe. Both aggressors launching together are
safe. Can a different legal timing cross 360 mV?

```sh
out/mirch --skew tests/skew/overlap.cir --delay Va,Vb=0:2n --gap 1n --limit 360m
out/mirch --skew tests/skew/overlap.cir --delay Va=0:2n --gap 1n --limit 360m
```

The [two-driver deck](overlap.cir) gives at most 0.303264068 V when
synchronous. The second command intentionally exits 1. Delaying Va by
about 0.995 ns produces at least 0.4326931104 V, and every allowed
schedule stays below 0.4326931105 V. The worst skew lies **inside** the
window. Independent checks use the shape of the two unit-step responses,
`exp(−t)/4` and `t exp(−t)/2`, with t in ns. For 10 ps ramps, d = 0.01,
their maxima occur at d and `d/(1−exp(−d))` respectively.

The [series RLC deck](ringing.cir) is a different trap. Equal launches
cancel completely. Delay Va while keeping Vb fixed. The legal maximum
is 1.260524327 V within 1 nV. One driver's first crest coincides with
the other's first trough at a lag of half the damped period, about
3.15746 ns. Delaying Vb instead changes the maximum to 1.728943800 V
because the first crest can arrive before the other launch.

```sh
out/mirch --skew tests/skew/ringing.cir --delay Va=0:5n --gap 1n
out/mirch --skew tests/skew/ringing.cir --delay Vb=0:5n --gap 1n
```

## Contract

Use a transient initialized at its operating point and one voltage
`max` or `min` measurement. Select it with `--observe NAME` when a
deck declares several outputs. The measurement window is closed.
[Checked experiments](../frontend/README.md#two-launches-one-observation) require
units such as `--delay Drive=0s:1ns --gap 1nV --limit 360mV`.
Each `--delay NAME=LO:HI` lets a PWL or PULSE source shift **as a whole** by any
nonnegative number of seconds between LO and HI. Before launch the source
holds its initial value. Unspecified shifts are zero. `--all LO:HI`
provides defaults for all PWL and PULSE sources. Explicit per-source windows
override the defaults. List several sources in one argument to share
a single unknown delay. For example, `--delay Va,Vb=0:2n` moves both
waveforms in lockstep even if their shapes differ. Distinct groups and
all other sources move independently. A source can belong to one group.
Nested jitter trees and other timing correlations remain outside the
model. An independent upper bound can be conservative when extra clock
constraints make the witness infeasible.

A pulse train shifts as one waveform. First Mirch resolves the nominal
corners with the transient source clock. Then it translates all of them
by the same delay, including earlier cycles that can leave residual
charge. This may differ by rounding from editing the delay parameter
and regenerating each corner. At most 4096 PULSE time/value pairs,
including the initial pair, are expanded per driver.

```sh
out/mirch skew examples/spef/pair.cir --ask 'dip v(y) min' --observe dip --all 0:500p
```

The result encloses the continuous extremum in volts between `lower`
and `upper` within `--gap` (default 10 µV). `witness.time` and
`witness.delays` are seconds. The nested bounds enclose the voltage at
that time for those shifts. Round-trip the numbers as binary64. Every
nonconstant switching source has a delay entry. A constant input with no entry
uses zero shift.

With `--limit`, a maximum must be at most the limit, a minimum at least
the limit. Exit 0 means pass or a completed range query. Exit 1 means
a witnessed violation. Exit 2 means unresolved against the limit, e.g.
a limit inside the computed interval. Exit 3 means the enclosure or
input failed. A successful solve can therefore have decision `fail`.

For extracted wiring try a [72-neighbor crosstalk search](../../bench/spef/window.md).
`--extract` selects the [sparse passive RC calculation](rc.md).
The method is also chosen automatically on larger RC networks. On circuits
that fit both solvers, Mirch can retry the other enclosure if the first
one fails. The reported gap and decision rules are the same.

## Why the search works

1. Eliminate grounded ideal voltage sources, acyclic grounded voltage
   buffers and static KCL rows. Sum the KCL rows of a floating capacitor
   component to expose its static common-mode constraint. Scale each
   inductor current by a power of two near its characteristic impedance
   to keep the state matrix balanced. Write the reduced system as
   `G x + C x' = P u + Q u'`. With `X=G⁻¹P`, `D=C⁻¹Q−X` and
   `H=−C⁻¹G`, the unit step on input i gives
   `Xᵢ + exp(Ht) Dᵢ`. Add the direct feedthrough term at the probe.
2. One adjoint row `probe × exp(Ht)` serves every port. Project its
   integral onto each column of D and sum shifted ramp responses using
   changes of PWL slope. Work with the exact parsed binary64 coefficients
   under IEEE round-to-nearest arithmetic with gradual underflow.
   Use extended precision when available. Every interval operation
   widens outwards and the global voltage gap applies at either precision.
   On a slab with `‖H Δt‖∞ ≤ 1/4`, Taylor degree 18 has
   omitted row norm at most `2 (1/4)^19 / 19!` times the initial row norm.
   Matrix propagation and integration include this tail. Repeatedly
   enclosing a rotating row in an axis-aligned box can make the box
   grow even as the circuit rings down. Square the enclosed transition
   matrix to cover 2, 4, 8, … slabs. To reach slab j, advance from
   slab j − 2ᵏ where 2ᵏ is the largest power of two dividing j. This
   limits the depth of successive interval products to O(log j).
3. For observation time t and independent delay windows [Lᵢ,Uᵢ],
   group the responses sharing a launch first. Then the maximum
   deviation is the **sum** of group maxima over ages
   [t−Uᵢ,t−Lᵢ]. Each maximum is at an endpoint, a knot or an interior
   stationary point. Enclose derivative signs between knots, retaining
   unresolved stationary brackets with bounded voltage variation.
4. Branch only on t. Over each time interval, one upper bound allows
   every driver to pick a different t. Another keeps each candidate peak
   as a constant and bounds the moving endpoint values by affine chords
   plus a derivative-range error. The sum of maxima of affine functions
   is convex, so its maximum is at a boundary. Pair the tighter upper
   bound with an actual legal rounded schedule. Negate the voltage for
   minima. Identical enclosed response data and timing windows permit a
   shared schedule and multiplicity-weighted bounds.

The dense calculation covers positive R, L and C, grounded V, independent I, and grounded E
buffers. Use DC, PWL or PULSE excitation. It requires resolvable conductance and
capacitance systems after elimination. Limits include 96 free nodes plus inductor currents before
static elimination, 8,192 impulse slabs and work caps for projection,
stationary brackets and time subdivision. Stiff, ill-conditioned or
nearly flat responses can exhaust the enclosure budget. The numerical
bounds apply to the represented linear network and independent windows.
They say nothing about uncertainty in the physical card.

## Replay and cost

```sh
python3 tests/skew/check.py out/mirch
python3 tests/skew/scale.py out/mirch --repeat 5 --output out/skew-results.json
```

[Checks](check.py) include the analytic case, current injection, minima,
bad inputs and exact rational randomized PWL envelopes and witnesses.
The `long_ringdown` check drives a 10 Ω, 10 nH, 1 pF series circuit
with a 100 ps ramp. At d643c49 the 5 ns window failed even at a 1 V
gap. Averaging the damped step over the ramp predicts a first crest of
1.8193104447002 V. With squared transitions a 1 nV request enclosed
that crest within 74 pV and the eighth crest within 53 pV when a delay
of up to 100 ps could shift it into the 4.8–5 ns window.

The [script](scale.py) splits the direct coupling into independently
timed aggressors. For 129 drivers it varies each ramp duration. For
16,385 drivers it repeats a shape. Every optimum in this table required
one common-time box because the separate peaks could align. The fixed
synchronous query previously needed 1,289 boxes at the tighter 1 nV gap.
Summing transfer columns of identical fixed launch waveforms before
projection now reduces that case to a single box.

Five interleaved fresh Python and engine launches with default GCC 13.3
Makefile flags on shared Linux x86-64, implementation 4452f43, warm file
cache. Timing includes generating the full deck, consuming the schedule
and replaying every launch analytically. Peak child RSS can include the
launcher footprint. Each row has two dynamic states. All fifteen runs
met the 1 µV gap. No simulator speed comparison is implied.

| Explicit drivers | Response shapes | Median ms [range] | Peak KiB | Largest gap |
|---:|---:|---:|---:|---:|
| 2 | 2 | 32.560 [32.012, 33.398] | 18,432 | 34.26 nV |
| 129 | 129 | 85.073 [81.725, 89.844] | 18,432 | 0.536 nV |
| 16,385 | 2 | 112.018 [109.950, 115.880] | 29,096 | 34.26 nV |

## Check the reported launches in other simulators

[Witness replay](replay.py) emits the actual delayed inputs in seconds
and observes an unloaded ideal copy of the victim voltage. Set `REFS` to
a directory containing `ngspice-47` and `Xyce-7.10.0`.

```sh
python3 tests/skew/replay.py out/mirch "$REFS" --output out/skew-replay.json
```

At revision 16e3233, replayed three schedules (overlap Va and ringing
Va or Vb) in each engine at 500 fs and 100 fs maximum step. Compare
the largest sampled voltage and the linearly interpolated sample at the
witness time to the lower endpoint of its voltage enclosure. Worst
absolute discrepancies across all schedules and both measurements were
52.2 nV and 2.44 nV for ngspice 47 KLU with Gear, and 12.0 nV and
1.54 nV for Xyce 7.10.0, respectively. All twelve runs passed the
10 µV replay budget. The grid results test three legal schedules.
The global bound comes from the launch search and interval operations.
