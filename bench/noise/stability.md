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

| `stability.status` | Meaning for the whole linear circuit |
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
time-zero values, and `unchecked` an unverified operating point. The
linear derivatives are independent of the DC values. Thermal sample
differences use source-free fluctuations (`source_free`).

Spectral noise lists `stationary_small_signal` and
`independent_noise_sources` in `assumptions`. Thermal sample differences
assume thermal equilibrium. Internal stability alone leaves source laws,
independence, integration accuracy, ideal white-noise bandwidth and
linear operating range to check. The CLI still refuses missing
semiconductor noise laws. In C++, see `NoiseReport::stability` and
[`equilibrium_stability(circuit)`](../../src/stability.hpp).

## How the check works

The [implementation](../../src/stability.cpp) removes independent voltage
sources from the homogeneous equations by contracting each tree and
summing its current balances. A floating source tree retains one unknown
potential. The two paths then check the full circuit before considering
any particular observation.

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

The second path stops above ten unknowns after source contraction, or
without extended IEEE arithmetic. Both paths stop above 65,536 original
unknowns or devices. Nonlinear devices, coupled inductors, delay lines,
compact cascades and synchronized replicas return `unknown`. The result
covers finite homogeneous modes with consistent initial data. It gives
no bound on transient amplification, impulsive responses to arbitrary
inputs, settling time or nonlinear startup. At `feedback=-.5m` the
nominal conductances cancel. The coefficient enclosure includes zero,
so the verdict is `unknown`. An isolated ideal LC pair and a passive RC
zero mode have separate regression tests for `marginal`.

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
The other measurements matched the base executable exactly.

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
