# Will two parallel diodes share the load?

At 500 mA total current, a DC solve gives a reassuring 249.99988 mA in
the first leg. Turn on the same pair and one branch reaches **492.57 mA**
in 6 ms. Two equal 100 mΩ series resistors delay the first 350 mA crossing
to 35.40 ms. A 12 ms simulation correctly reports no crossing in its window.

This [experiment](sharing.py) uses Mirch's [self-heating diode](../../docs/physics-ir.md).
Each diode has its own thermal mass of 1 µJ/K and thermal resistance to
ambient. Each has an optional external series resistor. The load ramps in
1 µs from 1 nA standby to the specified total current. A one-part-per-million
increase in the first diode's saturation current breaks the symmetry.
The 350 mA limit is a test criterion. The model omits heat transfer between
the junctions, ballast heating of the junctions and electrical parasitics.

## Replay

```sh
python3 bench/verify/sharing.py out/mirch --screen-only
python3 bench/verify/sharing.py out/mirch --report out/sharing.json
python3 bench/verify/sharing.py out/mirch --zero-start --report out/sharing-zero.json
python3 bench/verify/sharing.py --deck opposed | out/mirch -
```

The first command screens 27 corners with single-diode AC and DC analyses.
The full run adds a DC pair and ten startup tests. The third command sets
the current at the start of the ramp to exactly zero. The last prints and
pipes a single deck. Run `--help` to see all deck names.

## Two questions with different answers

**Can a small current imbalance grow?** For a perfectly matched pair, fix
the branch current `i` at half the load. Solve the scalar heat balance for
junction temperature `T` and forward drop `V`. With `g = ∂I/∂V`, `h = ∂I/∂T`
at this bias and `a = 1/Rth + jω Cth`, linearizing the electrical and
thermal equations gives

```
T = Tamb + Rth i V
V = (kT/q) log(1 + i/Is(T))
Z(ω) = (a - V h) / (a g + i h)
```

An opposing perturbation in the two legs leaves the total current fixed.
A resistor `R` in each leg then imposes `δV = -R δi`. The perturbation grows
at rate `[(V - i R) h / (1 + R g) - 1/Rth] / Cth`, which changes sign at
`R = -Z(0)`. Larger resistances damp this mode. A single 1 Hz AC solve
estimates this threshold. The verifier tests complex impedance at the
actual frequency against the formula. The reported critical value uses
the zero-frequency limit.

**Which resistor value puts a branch at the current limit after settling?**
Give the two branches resistors `R (1 - s)` and `R (1 + s)` for `s = 0.05`.
Compute the hot DC drops `V1` and `V2` separately at `i1 = 350 mA` and
`i2 = load - i1` with the specified diode mismatch. Equating bus voltages
gives

```
R = (V2 - V1) / ((1 - s) i1 - (1 + s) i2)
```

The script reports zero where the total load cannot exceed the criterion
or where this equality would require a negative resistance. This calculation
locates a stationary split. It makes no guarantee about root selection,
other mismatches, untested corners or transient peaks.

## Results

The screen covers −40, 27 and 85 °C, 175, 250 and 325 K/W, and loads of
350, 500 and 650 mA. The largest thresholds both occur at **−40 °C,
325 K/W, 650 mA**. The matched pair loses local stability below 215.46 mΩ
per branch. With opposed 5% resistor errors the 350 mA DC boundary is
615.34 mΩ. At the nominal 27 °C, 250 K/W and 500 mA, the respective values
are 116.98 and 127.17 mΩ.

The first branch produced these results at the cold corner on revision
`febf3bd` with 1 nA standby. An empty crossing means none in that window.

| Deck | R1 / R2 (mΩ) | Stop (ms) | End (mA) | First 350 mA (ms) |
|---|---:|---:|---:|---:|
| cold-low | 209 / 209 | 150 | 464.378 | 123.016 |
| cold-high | 228 / 228 | 150 | 325.001 | |
| equal | 240 / 240 | 6 | 325.000 | |
| opposed | 228 / 252 | 6 | 448.173 | 0.290 |
| near | 532 / 588 | 6 | 351.404 | 1.041 |
| higher | 589 / 651 | 6 | 349.899 | |

That revision failed all six cold starts at exactly zero current with
`E_SINGULAR` during initial DC bias. Reproduce with
`python3 bench/verify/sharing.py --zero-start --deck cold-low | out/mirch -`.
The diode's small-signal conductance at zero bias is about 10⁻¹⁸ S,
which rounds away when added to several siemens in binary64. Zero voltage
and zero temperature rise satisfy this initial operating point exactly.

## Independent checks

The reference solves the nonlinear branch split at each instant by
equating bus voltages in current coordinates. A safeguarded Newton solve
keeps both currents nonnegative. Subtracting logarithms analytically
preserves tiny asymmetries. Only the mean and half-difference of junction
temperature rises remain as ODE states. RK4 uses 32 and 64 ramp steps
followed by approximately 20 and 10 µs steps. It samples the peak and
linearly interpolates the first crossing. A halving of the reference step
must change each answer by less than a tenth of its budget.

End and peak current must agree within 1 µA, crossing time within 1 µs
and final temperature rise within 1 mK. The event status must agree
exactly. A missing crossing requires a successful solve with explicit
`no_crossing_in_window` and complete remaining measurements. The DC pair
can have multiple roots, so the verifier checks the bus voltage and both
temperature rises at the returned current split. The AC and DC screen
errors must be below 10 nΩ. Each single-diode DC voltage used in the
resistance calculation must agree separately within 10 nV.

Across the ten 1 nA runs on `febf3bd`, maximum discrepancies against
the finer reference were 60 nA, 73 ns and 0.014 mK, rounded up. These
are checks for this circuit, model and solver settings. The assessment
of missing events still depends on temporal resolution.

## A cold contact can hide the AC return

```sh
python3 bench/verify/weak_ac.py out/mirch --report out/weak-ac.json
python3 bench/verify/weak_ac.py --deck equal-1 | out/mirch -
```

Revision `1976683` resolves all six zero-current startup failures above.
A successful bias calculation exposed a second issue in the AC analysis.
Take identical diodes with 209 mΩ contacts at −40 °C and drive them with
10 aA DC plus a 1 kHz perturbation of 10⁻²² A. The bus should respond at
**200.087 nV**. That revision returned −9.69 × 10²⁶ V for its real part
with success status and a reported worst backward error near 5 × 10⁻¹³.

The [AC check](weak_ac.py) repeats eight biases from zero to 1 mA across
four contact configurations. It tests equal contacts, unequal contacts,
the same unequal pair with an ideal current probe, and a 2 kΩ contact in
the second leg. The reference bisects the split until the two DC bus
voltages agree. At each leg's own bias it combines the diode impedance at
1 kHz with its series contact before putting both legs in parallel.
This avoids adding the tiny diode conductance to the contact conductance.
At zero bias the thermal coupling vanishes. Each junction then has
impedance `kT/(q Is(T))`.

The complex voltage and any measured branch current must each agree
within one part per million of their reference magnitude. The check
counts failed solves separately from out-of-budget answers. Either kind
of failure gives exit 1. Revision `1976683` left five cases unresolved,
returned fifteen inaccurate answers with success status and passed twelve.
These deliberately extreme small signals stress linear algebra. The diode
law used here omits junction capacitance, shot noise and breakdown.

## A linear control at 1 Hz

```sh
python3 bench/verify/weak_ac.py out/mirch --sensor --report out/sensor.json
python3 bench/verify/weak_ac.py --deck passive-1f | out/mirch -
```

The optional six controls drive a 100 GΩ bias resistance in parallel
with 1 pF through a 1 mΩ contact. AC amplitudes of 1 fA and 100 pA
should produce the same complex input impedance. Repeat with a zero-bias
diode clamp, then replace it by its exact small-signal resistance.
The reference uses

```
Z = 0.001 + 1 / (10⁻¹¹ + Gclamp + j 2π × 10⁻¹²)
```

where `Gclamp` is zero without a clamp and `Is q/(k Tnom)` otherwise.
The larger input scales a linearized equation. Extrapolating that
response to a physical large-signal diode drive would be invalid.

On `febf3bd`, four controls exceeded 1 ppm despite successful solves.
Even the passive circuit had 376 ppm of error at 1 fA and 0.14 ppm
at 100 pA. With the clamp at 1 fA, Mirch returned
`70.6140 − j42.8863 µV` against `70.4845 − j42.6382 µV` analytically.
The reported worst backward error was below 8 × 10⁻¹⁷. The resistor
substitution produced the same error at 1 fA.

## Independent solver comparison

Revision `e452a62` passed all 32 cold AC cases and six sensor checks.
The largest relative errors were 8.48 × 10⁻¹¹ and 2.16 × 10⁻¹⁶,
respectively, rounded up. The two startup suites also passed.

Use [sensor_compare.py](sensor_compare.py) to check the two purely passive
sensor circuits against ngspice 47 and Xyce 7.10.0. The script requests
both SPARSE 1.3 and KLU from ngspice and checks which solver actually ran.

```sh
python3 bench/verify/sensor_compare.py out/mirch --ngspice "$NGSPICE" \
    --xyce "$XYCE" --report out/sensor-compare.json
```

The table gives the relative error in complex bus voltage in parts per
million. Each entry is the larger error at 1 fA and 100 pA. The first
two rows use the original contact and identical passive component values
on every simulator. The second adds the 2.58649 TΩ clamp equivalent.

| Circuit | Mirch `e452a62` | ngspice SPARSE | ngspice KLU | Xyce |
|---|---:|---:|---:|---:|
| 100 GΩ and 1 pF | < 10⁻⁹ | 375.98 | 677.16 | 1709.36 |
| Plus shunt resistor | < 10⁻⁹ | 5947.30 | 5092.41 | 2928.70 |
| Both controls | < 10⁻⁹ | < 10⁻⁹ | < 10⁻⁹ | < 10⁻⁹ |

In the controls the current source drives the sensor node directly.
The known contact drop `I × 1 mΩ` appears across an unloaded voltage source
from the bus to that node. This preserves the two node voltages exactly
because the bus has no other load. It removes the need to recover a weak
return from a large contact conductance. All four configurations then
agree with the analytic result to rounding precision.

Any miss beyond 1 ppm or an unresolved solve gives exit 1, including
misses by the comparison simulators. Here the twelve original-circuit
external results exceeded budget. All 32 runs produced measurements.
The JSON keeps each phasor, reference, error and executable hash.
The observations concern accuracy on these inputs with these solver
settings. They do not measure speed.
