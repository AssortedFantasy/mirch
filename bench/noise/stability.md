# Identical gain and noise, opposite startup

Could a finer AC sweep tell you whether an amplifier will regenerate?
Try [two equal RC branches](hidden.cir) driven together. One small edit
reverses a pole and leaves the entire measured spectrum unchanged.

```sh
out/mirch noise --input Vin --band 1 1Meg 1001 bench/noise/hidden.cir feedback=0
out/mirch noise --input Vin --band 1 1Meg 1001 bench/noise/hidden.cir
out/mirch run bench/noise/hidden.cir
python3 tools/test.py -j2 stability
```

Both designs have R = 1 kΩ and C = 1 nF per side. Gfb draws current
g (Va − Vb) from A to B. Add the two current balances and the feedback
cancels. Subtract them and the difference d = Va − Vb obeys

```text
C d′ + (1/R + 2g) d = 0
```

For g = 0 and −1 mS the differential rates are −10⁶ and +10⁶ per second.
The drive excites only the mean. Independent equal resistor noise excites
both modes with equal power. The differential denominator enters the
power as (1/R + 2g)² + (ωC)². Squaring hides the sign even at A alone.

[Replay](../../tests/stability/check.py) on the core build with this
change, base `cbc5735`. The kick is a 2 µV difference at time zero.

| Gfb | Gain at A, 100 kHz | Formal RMS at A, 1 Hz to 1 MHz | Difference after 12 µs | Growing modes |
|---|---:|---:|---:|---:|
| 0 | 0.846733 V/V | 1.930728 µV | 12.288 pV | 0 of 2 |
| −1 mS | 0.846733 V/V | 1.930728 µV | 325.510 mV | 1 of 2 |

Every complex gain and power density on the 1,001-point grid is checked
against the closed form. Both automatic and generic transients agree
with 2 µV exp(±12) within 0.005%. The model is linear, so regeneration
continues indefinitely. A real amplifier's limiting behavior requires
additional device physics.

## Read the answer in a script

Ordinary AC and noise JSON include a top-level `stability` object.
Numerical success still returns `status=ok` for a complete formal result.
For a noise budget requiring an internally stable circuit, one possible
host policy is

```python
def accept(row):
    return (row.get("status") == "ok" and
            row.get("stability", {}).get("status") == "stable")
```

| `stability.status` | Meaning for the whole small-signal circuit |
|---|---|
| `stable` | Every finite mode decays. A uniquely solvable static network has zero finite modes. |
| `unstable` | At least one mode grows exponentially. |
| `marginal` | A zero mode or undamped pair persists, with no growing modes. |
| `singular` | The check found no regular pencil, for example a floating component. An AC solve that fails still returns its original error. |
| `unknown` | Scope, size or arithmetic prevented a verdict. Read `reason`. |

`scope=all_finite_modes` includes disconnected nodes and modes hidden
from the drive or probes. An unstable network can still have a stable
individual transfer. Counts include multiplicities. Missing counts are
unresolved. `equilibrium=zero` identifies the zero state,
`dc_at_t0` the unique DC solution holding independent sources at their
time-zero values in a linear circuit, and `unchecked` an unverified
operating point. With `linearized_dc` the verdict applies to the
Jacobians at the bias used by the solve. Another bias can give a different
answer. Thermal sample differences use source-free fluctuations
(`source_free`).

Spectral noise lists `stationary_small_signal` and
`independent_noise_sources` in `assumptions`. Thermal sample differences
assume thermal equilibrium. Internal stability alone leaves source laws,
independence, integration accuracy, ideal white-noise bandwidth and
linear operating range to check. Stability can be checked by AC even
when a device has no noise law. In C++, see `NoiseReport::stability` and
[`equilibrium_stability(circuit)`](../../src/stability.hpp).

## How the check works

The [implementation](../../src/stability.cpp) removes independent voltage
sources from the homogeneous equations by contracting each tree and
summing its current balances. A floating source tree retains one unknown
potential. The check covers the full circuit independently of the probes.

* **`passive_rc`** handles positive R and C with independent sources.
  If the combined graph is grounded, G + C is positive definite after
  choosing time units. In coordinates where G + C becomes the identity,
  diagonalizing G also diagonalizes C. Each positive capacitance direction
  contributes a finite pole. A missing resistive return gives a zero pole.
  Connectivity counts both ranks, including redundant capacitor loops.
* **`routh`** also admits positive uncoupled L, VCCS (G) and VCVS (E).
  It uses the actual current and storage Jacobians to form det(G + sC),
  retaining algebraic feedback. A recurrence over occupied column subsets
  computes the coefficients. The capacitor graph rank plus the number of
  inductors bounds the degree. Outward intervals cover arithmetic on the
  parsed values and one binary64 step on current derivatives, including
  the reciprocal of R. Strict first-column sign changes in the Routh
  array count right-half-plane roots. Opposite signs of constant and
  leading terms in a quadratic prove one growing root even with a zero
  middle term. More generally a coefficient opposite to the leading sign
  proves growth without a count, since real factors and conjugate pairs
  with nonpositive real parts multiply to coefficients of one sign.

* **`blocks`** handles larger linear systems. Strong components of the
  current and storage stamps give a common block triangular ordering.
  The determinant factors, so one-way coupling preserves every pole.
  Each nonzero term counts, however small. For an RC block, bound each
  cross term in the real conductance form below by
  −|g| (|xᵢ|² + |xⱼ|²)/2. Nonnegative remaining weights with one positive
  weight per resistively connected component prove strict dissipation.
  Remaining blocks of up to ten unknowns use the determinant test.
  Multiple marginal blocks can form a Jordan chain and give `unknown`.

For larger blocks with positive diagonal storage and G = D + N with
positive diagonal D, bound the return matrix by T = D⁻¹ |N|. Sum absolute
off-diagonal stamps before cancellation. If Tᵏ applied to all ones is
strictly below one everywhere, the kth power of (D + sC)⁻¹ N contracts
for every Re(s) ≥ 0, excluding poles there. If all off-diagonal stamps
are nonpositive and the lower bound instead exceeds one everywhere,
the Perron root of −(D + sC)⁻¹ N starts above one at s = 0 and tends to
zero along the positive real axis. This proves a growing pole without
giving a count. The interval test stops after 128 powers. A shared
work limit bounds determinant and power iterations across blocks.

## At a nonlinear operating point

`linearized_routh` uses the full current and stored-charge derivatives of
the AC or noise analysis, including private unknowns, mutual flux and
current-controlled sources. It retains voltage source currents that
enter other equations. Each diagonal block uses the same Routh test
with a sparse determinant. Choose rows introducing few live columns
and discard a partial permutation as soon as it passes the last possible
row for a missing column. This keeps algebraic rows in the calculation
without inverting the storage matrix.

A pair of equal and opposite charge derivatives in the same column
contributes along a difference of two rows. Give every unmatched term
an edge to ground. The incidence rank bounds the polynomial degree
even for nonsymmetric storage. In particular a BJT with collector,
base and emitter resistances can have three private nodes but only two
junction charges. Stamp each junction with exact paired returns.
Rounding the terminal derivatives separately can create a third pole
with an enormous growth rate.

Before summing stamps, multiply each equation by a positive power of
two. Center its smallest possible bit and largest possible sum in the
host's exponent range. Every determinant term picks one entry per row,
so this scales the polynomial by one constant and leaves all poles fixed.
Check the range of partial products as well. The [ring test](../../tests/stability/check.py)
scales all 13 stages by factors of 10⁻¹⁸⁰ and 10¹⁸⁰ on either side of
regeneration, including on hosts with binary64 `long double`.

Alongside each coefficient, sum the absolute products before cancellation.
A bound on the number of additions and multiplications per product
encloses roundoff in both sums and one binary64 step per nonzero
derivative, with exact charge dependencies retained. Unsafe exponent
ranges, subnormal inputs, uncertain degree or uncertain Routh pivots
can give `unknown`. This bound covers arithmetic on the supplied derivatives.
It does not enclose the error in solving for the bias or in device physics.
A block may have at most 64 unknowns. Dense blocks can exhaust the work
limit earlier.

[Replay the checks](../../tests/stability/check.py) with
`python3 tools/test.py stability bench/stability`. At base `e989348`,
a disconnected MOS drain gave `unknown`. With the change, the hidden
rate goes from +10⁶ to −2 × 10⁶ per second as the gate rises from 0 to
2 V. Both visible gains remain 0.846733 V/V at 100 kHz. The 13-stage
ring has two growing modes at 1.2 mS and gives `unknown` at the predicted
boundary of 1 mS / cos(π/13). The generated `biased` and `biased_blocks`
cases supply 2 S of each prescribed diagonal through a MOS transistor
at zero drain bias. All 210 mode counts matched. Their formal AC results
were unchanged from the base executable.

The active paths require extended IEEE arithmetic. All paths stop above
65,536 original unknowns or devices. Delay lines, compact cascades and
synchronized replicas return `unknown`. The result
covers finite homogeneous modes with consistent initial data. It gives
no bound on transient amplification, impulsive responses to arbitrary
inputs, settling time or nonlinear startup. At `feedback=-.5m` the
nominal conductances cancel. The coefficient enclosure includes zero,
so the verdict is `unknown`. An isolated ideal LC pair and a passive RC
zero mode have separate regression tests for `marginal`.

## Is the symmetric SRAM bias attracting?

[One 6T cell](../../tests/stability/retention.cir) with its word line
low and both bit lines high can solve at equal storage voltages. With
a verified [ASAP7 all-corners kit](../../docs/pdk.md), run

```sh
python3 tests/stability/retention.py out/process/asap7-corners
```

In the first determinant calculation the leading degree was unresolved. The CMG terminal
derivatives nearly cancel in a charge sum. Two strict coefficient signs
still prove exponential growth, since real linear and conjugate quadratic
factors with roots in the closed left half-plane have coefficients of
one sign. With this change the verdict is `unstable`. Both counts remain
unresolved.

Check the verdict by giving the bit a tiny kick in either direction.
If the differential admittance at 1 GHz is approximately G + jωC, the
early growth rate should be −G/C = ω Re(Z)/Im(Z). After a 0.2 ps
triangular ±1 nA pulse, measure the logarithmic change in the node
difference from 1 to 5 ps. Both signs with 50 fs and 5 fs step caps
gave the following rounded rates in inverse seconds.

| Corner | Supply | AC estimate | Nonlinear transient |
|---|---:|---:|---:|
| TT | 0.70 V | 4.68665 × 10¹¹ | 4.68665 × 10¹¹ |
| SS | 0.63 V | 2.39814 × 10¹¹ | 2.39814 × 10¹¹ |
| FF | 0.77 V | 7.21054 × 10¹¹ | 7.21054 × 10¹¹ |

This checks a local growth prediction with the same device model.
It leaves the retained bit after a [four-cell read](../asap7/SRAM.md)
to a separate experiment.

## How weak a return can matter?

The [64-stage check](../../tests/stability/check.py) puts 1 kΩ and
1 nF at each node. Each stage after the first draws −2 mS times the
previous voltage. A return transconductance g from the last stage back
to the first gives (1 + s × 1 µs)⁶⁴ = −1000 g × 2⁶³ with g in siemens.
Run `python3 tools/test.py stability`. At base `d381c6c` all three
verdicts were `unknown`. All three still read 0.537029272146315 V at
the first node with 1 V drive at 250 kHz.

| Return g | Analytic rightmost real part, per second | Verdict |
|---|---:|---|
| −10⁻²⁵ S | −103,446 | stable |
| −10⁻²⁰ S | +73,251 | unstable |
| +1.085 × 10⁻²² S | −1,193 | unknown |

The last loop has DC magnitude above one. Its sign defeats the growth
argument. A 1 fF return capacitor alone also closes a feedback path and
takes this high-gain example outside the diagonal-storage test.

## Harder cases and sweep cost

[Generate known spectra](stability.py) by applying integer similarity
transforms to diagonal matrices with signed rates. With unit capacitors
the poles remain the negatives of those rates, even after the current
sources cross-couple the nodes. The generator checks one through ten
states. To compare against a core executable built from `cbc5735`, run

```sh
python3 bench/noise/stability.py --baseline /path/to/earlier/mirch
python3 bench/ac/bus.py --runs 5 --baseline /path/to/earlier/mirch
```

With every node driven, all 200 mode counts matched (96 stable and 104
unstable). Driving just the first node gave the same verdicts on 195
successful solves. Both versions refused cases 99, 112, 136, 159 and
172 with `E_RESIDUAL`. Their formal AC balance remains unresolved.
The other measurements matched the base executable exactly. A third
pass joins groups of 20 circuits with one-way coupling and permutes the
nodes. All ten networks from 20 to 200 states recovered the prescribed
counts, 170 growing modes out of 1,100 in total.

A [frequency-only retune](../../docs/stream.md#sweep-a-frequency) keeps
the check for one binding. Component edits invalidate it even if the
requested gain remains identical. On the [coupled bus](../ac/README.md#coupled-wires),
five alternating trials per row and executable gave these full-script
wall times in ms (median with range). Shared Linux x86-64 host, GCC
13.3, Makefile defaults.

| Job | Base | With stability |
|---|---:|---:|
| One point | 75 (66–97) | 84 (74–110) |
| 113 frequencies | 213 (189–224) | 209 (193–216) |
| Bridge edit and undo, 339 points | 522 (456–527) | 571 (496–628) |

All 30 runs passed. Both builds stayed within 6.7 fV and 20 aA of the
independent spatial-mode calculation. Peak child RSS reached 16,848 KiB
at base and 17,104 KiB with the check. The ranges overlap throughout,
so these trials cannot isolate a small cost or speed difference.
