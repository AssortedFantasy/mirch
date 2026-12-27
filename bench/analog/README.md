# Precision analog and regeneration

Run these from the checkout root.

```sh
make
python3 tests/transient/check.py out/mirch
out/mirch bench/analog/settle.cir
out/mirch bench/analog/osc.cir
out/mirch --generic bench/analog/common.cir
out/mirch --generic bench/analog/latch.cir
```

| Input | Independent prediction |
| --- | --- |
| [settle](settle.cir) | Ringing returns outside the ±100 nV band at 176.607372 ns and inside at 187.072238 ns. The fifth peak exceeds the band by 15.174 nV. Samples at 175 and 187.5 ns are both inside. |
| [regen](regen.cir) | A 1 nV step into positive feedback reaches 100 mV at 303.290660 ns. Reverse the input and use a falling threshold for the opposite decision. Zero drive must stay zero. |
| [common](common.cir) | A 2 nV imbalance grows as exp(t / 1 ns) on a 50 mV/ns common ramp. The differential signal reaches 0.97033039 V after 20 ns. |
| [skew](skew.cir) | Single-ended controls see a 1∶2 neutral ramp and a 2∶−1 growing mode. The first output reaches 1.5 V at 19.395651 ns. |
| [latch](latch.cir) | While all four MOS channels are saturated the squared terms cancel in the drain-current difference. The imbalance obeys the same exponential as above through 100 mV, reached at 17.727534 ns. Rail saturation follows. |
| [osc](osc.cir) | A lossless parallel tank starts at 1 V with zero inductor current. Voltage is cos(t / 10 ns), current is 10 mA × sin(t / 10 ns). The billionth falling zero occurs at (2×10⁹ − 1.5)π × 10 ns. |

See [the transfer functions](../../docs/research/analog.md). The tests additionally
perturb a threshold through the tangent fifth peak, compare arbitrary-window
crossing ranks against exhaustive enumeration of growing, undamped and
decaying spirals, and challenge dispatch with dependent ICs, a diode,
critical damping, a time-dependent source and a third state.

## Direct linear measurements

With `init=given`, DC drive, linear R/V/I/G/E devices and one or two
independent C/L states, `linear-flow` can answer all transient measurements
without time stepping. The CLI tries narrower RC methods first. Use
`--generic` or `--trace` to force the stepper.

1. Hold C voltages and L currents fixed. The ordinary device Jacobian
   augmented by those constraints maps their values to all terminal
   voltages and currents. Solve for its offset and each column using one
   matrix, then check physical KCL again. Dividing C currents by C and
   L voltages by L gives the affine state equation x′ = Ax + b.
2. For any voltage difference or branch current, the derivative g
   satisfies g″ − tr(A) g′ + det(A) g = 0 in two dimensions.
   Integrate its real exponential modes or complex conjugate pair to
   obtain the signal and signed area, including a possible ramp.
3. A sum of two real exponentials has at most one isolated zero. With
   complex poles h ± jω, extrema are spaced π/ω apart. Even and odd
   sequences of extrema each move monotonically since their offsets
   from equilibrium scale by exp(2πh/ω) per turn. Only the first and last
   extrema of each parity can matter for min/max. For a crossing of given
   direction, eligible complete arcs form an integer interval. Intersect
   two binary searches, jump to the requested rank and solve on that
   single monotone arc with safeguarded Newton and bisection. Test clipped arcs at both ends separately.

The factorization uses doubles. Measurement arithmetic uses long double.
Times and component values enter as doubles. With a billion turns even a
relative frequency error of 10⁻¹⁶ accumulates roughly 0.6 µrad of phase.
The direct method declines near-coalescing poles, singular or unbalanced
elimination, and extreme growth or phase spans. A threshold too close
to an extremum for a reliable comparison can return `uncertain_crossing`.
The cancellation guards are heuristic. This is not an interval certificate.

## Matched settling runs

```sh
python3 bench/analog/run.py --repeat 7
```

Install [ngspice and Xyce](../../docs/references.md) or pass
`--engines direct generic` for a Mirch-only comparison. Use `--refs DIR`
to select an existing reference installation.

The script builds the same feedback loop and measures the fifth peak and
both upper-band crossings after 155 ns. It scores against the independent
two-pole step response, requiring both timings within 500 ps and the peak
within 5 nV. The extra peak criterion requires preserving the small
overshoot. The sweep varies C2 from 99.6 to 100.4 fF. The edit replaces
10 MΩ with 1, 2, 4 and 1 series sections of equal total resistance.

Median elapsed ms over seven shuffled runs on a shared host, warm caches
and fresh simulator processes, before the later Newton acceleration. Each row uses the fastest passing setting
tested for each simulator. This includes deck generation, simulation and
parsing through the requested values. It excludes the Python interpreter
startup, creation of the temporary directory and offline scoring.

| Work | Mirch direct | Mirch generic | ngspice 47 KLU | Xyce 7.10 |
| --- | ---: | ---: | ---: | ---: |
| Cold | 2.213 | 2.831 | 6.884 | 54.504 |
| 9-point sweep | 2.939 | 6.249 | 12.798 | 125.233 |
| 4 topology edits | 2.088 | 5.994 | 8.894 | 220.367 |

Direct measured below 1 fs and 1 pV error by this oracle. Its speed is
limited by process launch for these inputs. Generic passed with 3 ns
maximum step and relative tolerance 0.001, worst 152.36 ps and 0.824 nV.
At that setting **both references failed every trial** with 2.30–2.56 ns
worst timing error per workload. Both passed at 1 ns and 0.0001, worst
333 ps and 1.70 nV. The script also tests 0.2 ns and 1e−7, where generic's
366.5 ms sweep is slower than ngspice's 46.3 ms sweep. Equal settings
do not impose equal measured error. The direct solution uses no time grid.

Mirch uses batch substitutions, ngspice uses alter or source, and Xyce
uses .step with separate processes for distinct topologies. Startup thus
strongly affects the Xyce edit result. The fresh worker records full
measurements, failures and child peak RSS in `out/feedback.jsonl`. Measured
peak RSS was at most 15 MiB for Mirch and ngspice, 55.75 MiB for Xyce.
The Python parent's inherited footprint floors this metric near 15 MiB.
These small tests establish a crossover only on the tested settings and
cannot rank the engines on arbitrary analog circuits.

## Damped ring-down

An unforced parallel tank with a 500 kΩ leak across 100 pF and 1 µH has
voltage `exp(-α t) [cos(ω t) − α sin(ω t)/ω]` from a 1 V start,
where α = 1/(2RC) and ω² = 1/(LC) − α². At 63 ms the envelope is
roughly 10⁻²⁷⁴ V. Subtracting modal coefficients to recover the DC
limit left a spurious 5.42×10⁻²⁰ V tail. The direct solver now retains the
zero-state output for unforced dynamics. When the threshold is exactly this
limit, dividing by a positive exponential before testing the sign keeps
the millionth zero identifiable even when the envelope underflows double.
This is a test of the mathematical model. Physical noise would dominate
such a signal.

## Interpreting an absent pulse

The [observation experiment](observe/README.md) demonstrates a genuine
pulse missed by both accepted samples and an SDIRK2 extension. A rational
KCL check can prove or exclude a pulse from the same records for a small
class of linear circuits. The ordinary solver remains unchanged.

## Observation order and cancellation

Suppose x′ = −x, y′ = y, x(0) = 1, y(0) = 10⁻³⁰. At t = 70, y is
2.51543867 V. Combining derivatives into a single differential probe
before isolating the two modes rounded the growing component away.
The solver could report x−y ≈ 0 alongside y ≈ 2.51544 V. At 10⁻¹⁵,
adding that probe could instead force all earlier observations onto a
different solver. The analytic path now decomposes the state once and
then applies each probe to those same modal coefficients. Regressions
compare unchanged answers bit-for-bit and check a physical VCVS measuring
the same difference.

[cancel.cir](cancel.cir) requires a second separation. The state obeys
x′ = x + y + I and y′ = −y with x(0) = −1/2, y(0) = 1 and I = 10⁻³⁰.
The growing coordinate x + y/2 starts at exactly zero and equals
I(exp(t)−1). Summing the initial derivative first can lose I completely.
For distinct real poles p and q, apply P = (A−qI₂)/(p−q) to the initial
condition and forcing separately. The projected initial derivative is
p P x₀ + P b. The direct method recovers x(70) = 2.51543867 V.

The deliberately ill-conditioned case also exposes a limitation of
`--generic`. One double-precision stepper run gave −1.11×10¹² V after 70
e-folds. Small residuals at each accepted step cannot prevent roundoff
transverse to the decaying trajectory from becoming the dominant drive.
The [generic guard](../../tests/transient/README.md) now rejects this
trajectory at 37.20 s, when C1 has stepped to −6.32 mV against a modal
prediction of +14 fV. A generic run or trace reports `E_GROWTH` rather
than emitting an apparently successful answer. The direct method also
compensates independent current source summation so opposing 1 A biases
do not erase a 10⁻³⁰ A perturbation between them.

## Starting from exact balance

```sh
python3 bench/analog/stress.py out/mirch
python3 bench/analog/stress.py out/mirch --print dc-18-a-pre | out/mirch --generic -
```

[stress.py](stress.py) prints only discrepancies and diagnostics. Pass
two executables to compare them on identical decks. The latch starts
with both outputs at 0.5 V. While both sides remain in saturation, the
difference d between the driven side and its opposite obeys exactly

```text
d′ = d/(1 ns) + I(t)/(1 pF).
```

The square-law terms cancel between complementary pullup and pulldown
at each node. A positive constant I reaches 0.1 V at
`1 ns × log1p(10⁻⁴ A / I)`. For a linear ramp from zero at 1 ns to I at
1.1 ns, add `1.1 ns − 1 ns × log(expm1(0.1)/0.1)`. The oracle also checks
the settled polarity, balanced common-mode pulses, saturation discharge
under a prescribed gate ramp and total returned gate charge.

On the original generic solver, 24 of 48 latch kicks missed the event
or its 10 ps timing budget. Moving the current source from first to last
can change both stage increments before the endpoint rounds to the same
voltage. The [stage replay](observe/README.md) locates these losses.
With the [startup check](../../tests/transient/README.md) the 24 weak
kicks from 10⁻¹⁷ through 10⁻²⁰ A give explicit `E_GROWTH` failures.
The stronger kicks and all six balanced controls pass. Of 24 independent
switch tests, `charge-100000-8-0.9` missed the 10⁻¹⁶ C target on the
same build, returning 1.633×10⁻¹⁶ C for a zero integral. This last
discrepancy occurs without feedback. A separate build with one-sided
source current handling resolved it to 1.163×10⁻²⁵ C, passing all 24
switch checks. These are tests of ideal equations
and numerical resolution. Real noise could dominate a much larger drive.
