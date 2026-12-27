# Does a missing edge mean there was no pulse?

A designer checking a receiver wants to know whether its input briefly
rose above threshold and returned below. This experiment separates the
accepted samples, the curve one draws through them and a statement about
the specified circuit over a continuous interval.

```sh
make -f Makefile -f bench/analog/observe/Makefile all out/trajectory
D=bench/analog/observe
python3 "$D"/check.py
python3 "$D"/pulse.py "$D"/hidden.cir
python3 "$D"/pulse.py "$D"/alias.cir --corrections 0
python3 "$D"/pulse.py "$D"/alias.cir
python3 "$D"/pulse.py "$D"/driven.cir
```

The recorder below observes the generic trajectory. The auto solver can
also answer the two feed-forward examples directly. Each rise or fall request supplies a signal, a window and a threshold.
For each such request the experiment asks **one additional question**.
Did the continuous voltage take strictly low, high, then low values in
that order within the window? This differs from counting an incoming
arrival, which includes a touch. A high signal throughout the window
is reported separately as above, without a complete pulse.

| Evidence | What it says |
| --- | --- |
| `chord` | Events and extrema of linear interpolation of endpoint records. The CSV has these endpoints. |
| `extension` | Events and extrema of a quadratic extension using the two accepted SDIRK2 increments. Shown for grounded storage voltages or inductor currents with linear charge. |
| `physical.verdict = pulse` | Ordered strict witnesses establish a rising and a falling crossing between reported sign brackets. They need not be unique or the first. |
| `physical.verdict = absent` | A bound places the entire window strictly on one side. |
| `physical.verdict = unresolved` | The bound is inconclusive or this circuit is unsupported. No physical verdict follows from unanimous interpolants. |

Here physical means the ideal equations on the elaborated binary64
parameters and initial conditions. There is no fabrication uncertainty,
noise model or proof of the device model itself. A failed solve never
returns a completed observation record. An unresolved observation is data
in this experiment. It does not make the experiment process fail.

## Two holes in a one-step trace

[hidden.cir](hidden.cir) charges a 1 nF capacitor with a current ramp
from +4 nA to −4 nA over 1 µs. In normalized time s the voltage is
1 V + 4 µV × s(1−s). Both endpoints are 1 V. The input clears a threshold
750 nV above that baseline for half the interval. The stage extension
finds the pulse. The endpoint trace misses it.

[alias.cir](alias.cir) hides a pulse even from the stage extension.
Let g = 1 − 1/√2. Up to input rounding, the two capacitors obey

```text
x(s) = 1 + 4e−6 (g² − 2gs + s²/2)
y(s) = 1 + 4e−6 (g²s − gs² + s³/6).
```

The first SDIRK stage computes x₁ = 1 + 4e−6 [g² + g(−2g + g)] = 1.
The endpoint x₂ = 1 as well. The controlled source sees zero drive at
both stages. Both interpolants of y stay at 1 V. A rise test at +15 nV
and another at +50 nV both report no crossing on those curves.

The KCL check first returns unresolved for both. Integrating the
reconstructed x once into y on the **same accepted records** isolates
the peak between 171.38 and 171.88 ns, about 27.754 nV above baseline.
This proves a pulse above +15 nV and excludes one above +50 nV.
[driven.cir](driven.cir) exercises propagation through multiple steps,
a resistor and source corners, with an independent exponential oracle.

## Solve the two hidden pulses from KCL

```sh
out/mirch bench/analog/observe/hidden.cir --explain
out/mirch bench/analog/observe/alias.cir --explain
out/mirch bench/analog/observe/alias.cir --generic
```

All three commands exit 1 because at least one requested event is absent.
The first two report a rising crossing at 250 ns and about 53.022 ns
respectively, a missing higher threshold and the continuous peak.
`--generic` and `--trace` retain the ordinary SDIRK samples and their
limitations. For example the generic alias trace misses the lower crossing
too. A missing event from that trace alone remains inconclusive.

[The auto solver](../../../src/polynomial.cpp) accepts up to 32 nodes
and 256 devices with `init=given`. Each node has one grounded capacitor
or one fixed grounded voltage supply. The remaining devices are DC or
PWL current sources and linear G sources in feed-forward order. At least
one PWL current is required. There can be up to 256 knots including the
run endpoints, and 256 pairs per PWL. Feedback, resistors, coupled
capacitors and other laws go to the usual solvers.

Within each source span, integrate the current polynomial for each
capacitor in dependency order. Every integration adds at most one to the
degree. All terms survive, including terms that vanish at every sampled
stage. Evaluate supply currents by KCL after computing every state.
The implementation uses the [outward-rounded interval operations](../../../src/skew/interval.hpp)
on the parsed binary64 values. It requires round-to-nearest and at least
64 bits of significand precision for `long double`. It restricts each
polynomial to the requested window and converts to Bernstein controls.
The control hull covers the entire span. Its adjacent differences bound
the sign of the derivative.

The directional search skips cells strictly away from the level or
strictly moving the other way. It counts a crossing only after proving
strict monotonicity and opposite signs, then isolates the time. The
returned time estimates the bracket midpoint. A touch, a level too
close to a window endpoint, or exhaustion of the search budget can
give `uncertain_crossing` before the requested rank. Extrema also use
subdivision, returning `uncertain_extremum` on exhaustion. The depth
limits are 32 for crossings and 36 for extrema, with 2048 subdivisions
per query. The separate rational checker below remains useful for
resistive networks and as an independent comparison.

## What the interval check proves

[trajectory.cpp](trajectory.cpp) emits one inspect record, geometry,
initial state, each accepted endpoint and both stage increments, then
observer summaries. It feeds the [same arc visitor](../../../src/logic/events.hpp)
as the logic solver. A root bracket there describes a particular interpolant.
It is separate from the native solver step and the sign brackets below.

For a storage variable, match the accepted endpoints and the first
stage derivative. With increments d₁,d₂ and endpoint chord L, use

```text
P(s) = L(s) + s(s−1) (g d₂ − d₁) / [g(1−2g)].
```

The internal stage state is not in general a second-order accurate sample
at s = g. The derivative construction reproduces a quadratic exactly in
ideal arithmetic. The subsequent proof permits any polynomial candidate.

[pulse.py](pulse.py) independently rebuilds KCL for explicit grounded C
states, resistors, G sources, fixed grounded supplies and DC or PWL current
drive, with given ICs. All free nodes must have one grounded capacitor.
For an interval of duration h, write x′(s) = h[A x(s) + b(s)]. Splitting
at every PWL corner makes b affine. Optionally replace P by

```text
P(0) + h ∫₀ˢ [A P(u) + b(u)] du.
```

This Picard correction can be repeated up to three times. For each
candidate, bound the infinity norm of the residual P′ − h(AP+b) by R
using its Bernstein coefficients. At a row attaining the largest absolute
error, its upper right derivative is at most h μ times the error plus R,
where μ = maxᵢ(Aᵢᵢ + ∑ⱼ≠ᵢ |Aᵢⱼ|). Hence a uniform error bound on the
whole interval is

```text
exp(max(0,h μ)) × (incoming error + endpoint mismatch + R).
```

The initial center is the specified IC vector. Each step carries its
bound forward and charges any discontinuity between consecutive candidate
polynomials. The checker uses rational arithmetic, an exponential
majorant (1−z/m)⁻ᵐ with m ≥ 2z and upward dyadic rounding of the radius.
It declines z above 32 or unusably large enclosures. Differential probes
sum the participating state error bounds.

Restrict the polynomial to each query window. Subdivide near possible
peaks and threshold intersections. Bernstein hulls expanded by the error
bound apply over entire cells, even at the subdivision limit. Endpoint
witnesses bound the peak from below. Cells whose upper bounds can still
reach it supply a conservative time window. The checker rounds exported
bounds outward, and compares strict witnesses after that rounding.

## Design conclusions

Reordering requests and adding an uncrossed threshold must preserve
every accepted point, stage increment and prior observation here.
A **crossed** threshold can request finer steps. Since `6d68d8e`, the
adaptive solver also controls the slope at requested voltage crossings.
On `driven.cir` at `cbc5735`, adding a 0.1 V fall narrowed the interval
around the analytic crossing at 1.5177912 ns from 28.95 ps to 6.86 ps.
The [check](check.py) requires refinement there, identical earlier
samples and measurements, agreement with both CSV traces and independent
rise and fall bounds. A later crossing can change subsequent steps.

The recorder stays opt-in because retaining stages
for every voltage is expensive. A future reader could select coordinates
and retain local residual envelopes online.

An observation should state its signal, window, predicate, coverage,
witness and numerical basis. A solver method name alone does not tell
a designer whether a missing event is safe. Keep the nominal estimate
available even when the requested decision is unresolved. If a new
probe requires another numerical path, preserve existing answers and
expose how the new one was obtained. An explicit refinement can produce
a new trajectory for the entire comparison.

The checker is a small independent experiment. Dense matrices and
rational polynomials are unsuitable for large runs. A global infinity
norm can also let an unrelated unstable state spoil a useful local bound.
The interesting next move is to confine the proof to the causal cone of
the observer and bound currents at its interface. Directed rounding in
small sparse blocks would make such certificates practical without
retaining every step globally.

## Where does a startup signal disappear?

```sh
python3 bench/analog/observe/seed.py
python3 bench/analog/observe/seed.py --step 10p
```

[seed.py](seed.py) starts the complementary latch exactly centered and
injects a current I into one side. The first accepted step exposes three
separate losses. The script compares ordinary and compensated summation
of the three startup currents in deck order, the observed raw stage
increments, the rounded endpoint and the exact continuous differential
voltage. With C = 1 pF, z = h/(1 ns) and g = 1 − 1/√2, the stage predictions
for the scalar differential equation are

```text
d₁ = g h I / [C (1−g z)]
d₂ = h I (1−g² z) / [C (1−g z)²].
```

In one 12 ns step with I = 10⁻²² A the two channel currents of ±62.5 µA
erase the drive in an ordinary sum when the current source appears first.
Both measured increments vanish. Placing the source last recovers d₁
to 16 digits, about −1.398×10⁻¹⁹ V. The stage voltage still rounds to
0.5 V. The measured d₂ is −2.009×10⁻¹⁹ V instead of −5.586×10⁻²¹ V.
The differential endpoint rounds to zero in both orderings.

Even in ideal arithmetic this step has the wrong sign. The continuous
solution at 12 ns is +1.628×10⁻¹⁴ V. The experiment stops here while the
absolute error is still small. [A longer run](../README.md) magnifies
this discrepancy until the nonlinear growth check rejects the trajectory.
A small maximum step can fix integration error while losing still more
increments to rounding. A robust solution would preserve the small
differential coordinate throughout stamping, solving and state updates.
