# Can a series resistor keep startup below 1 A?

A synthetic 2:1 transformer feeds 4 Ω from a 12 V **peak**, 50 Hz sine
source with 0.4 Ω series resistance. Choose a primary ballast resistor
from 1.0, 1.1 and 1.2 Ω, each ±5%. Require at least **5 V peak** at the
load in steady state and at most **1 A absolute primary current** in the
first cycle, at any closing phase. Both winding currents start at zero.

**Only 1.1 Ω passes the linear model. The measurements leave actual inrush
undetermined.** A counterexample below reaches 1.49 A even with this part.

```sh
out/mirch run bench/magnetics/loaded.cir
out/mirch run bench/magnetics/loaded.cir coupling=-.98
out/mirch run bench/magnetics/loaded.cir ballast=1.155 load=4
python3 bench/magnetics/check.py --deck | out/mirch run - ballast=1.045
python3 bench/magnetics/check.py --show
```

## From bench data to a coupled pair

Assume the following small-signal measurements after removing series
resistance from the inductance tests. Keep those resistances in the circuit.

| Input | Value |
|---|---:|
| Open-circuit primary and secondary self-inductances | 100 mH and 25 mH |
| Primary inductance with the secondary shorted | 3.96 mH |
| Winding DC resistances | 0.6 Ω and 0.15 Ω |
| Open-circuit voltage polarity at the two marked ends | same |

Shorting the ideal secondary gives `Lshort = Lp − M²/Ls`. Thus
`|k| = √(1 − Lshort/Lp) = 0.98`. Polarity sets the sign, so
`M = k √(Lp Ls) = +49 mH` with both marked terminals first. A nameplate
turns ratio alone would leave the inductances, coupling and losses open.

The [deck](loaded.cir) drives the secondary return to a separate 7 V DC,
3 V AC reference. Measure across the load. The only external connection
to this side carries zero current in the model. This checks the lack of a
conductive winding path while fixing a floating common mode. It says
nothing about insulation ratings or capacitive feedthrough.

At 50 Hz the nominal result is **5.030886 V at −0.4119°**. Reverse either
the coupling sign or the secondary pins and magnitude stays the same while
phase moves 180°. The [checker](check.py) compares against an independently
reflected load at 5, 50, 5,000 and 500,000 Hz. It also adds a 6.25 mH
tertiary with a 3 Ω load and all three couplings 0.999999. These are
equation checks. Winding capacitance and frequency-dependent loss are absent.

## The resistor decision

| Part | Primary peak at −5% | Load peak at +5% | Linear decision |
|---|---:|---:|---|
| 1.0 Ω | 1.005404 A | 5.044316 V | Overcurrent |
| 1.1 Ω | 0.997605 A | 5.016183 V | Pass |
| 1.2 Ω | 0.989925 A | 4.988318 V | Insufficient output |

With nominal 1.1 Ω the steady-state primary peak is 0.725768 A.
Closing at a voltage crest gives 0.740263 A in the first cycle.
A rising zero gives **0.993154 A**. Change the load to 8 Ω and that
last result drops to 0.789469 A. The source and both winding resistances
matter. An extra ohm in the primary winding is equivalent here to an
extra ohm at the source. Only the ballast tolerance varies in the table.

The table uses Mirch with 512 linear segments per cycle, the nominal
comparisons 1,024. The [independent reference](reference.py) uses an
exact sine and solves two coupled current equations. It matches initial
currents and right derivatives with two decaying modes plus the forced
sinusoid. The nominal worst peak is 0.99315678 A at 6.500286 ms.
It checks both signed extrema, both currents at 3.5 ms and the primary
voltage integral there. Error budgets including input interpolation are
30 µA primary, 40 µA secondary and 1 µV·s. To enclose extrema between
reference times, the deviation from the endpoint chord is at most
`max |i″| Δt²/8`. The checker bounds the curvature by summing the
mode magnitudes times their squared rates, bisecting possible improvements
above 0.1 µA. Arithmetic uses double precision.

## Why two resistor endpoints and one closing phase suffice

Let R and Q include all primary and secondary resistances. The primary
current per volt has transform

```text
H(s) = (Q + s Ls) / [(R + s Lp)(Q + s Ls) − s² M²].
```

The denominator is positive at zero and negative at −Q/Ls, with positive
leading term. The zero lies between the two negative poles. Thus the
impulse response h is a positive sum of two decaying exponentials.

Drive with exp(jωt) from rest and call the complex current z = C + jD.
C starts with a voltage crest, D with a rising zero. At each time the
largest absolute current over all phases is |z|. Differentiating the
convolution gives `z′ = h + jωz`, so `(|z|²)′ = 2hC`.

* C is positive throughout the first quarter after closure. Until the
  half-period T, `ωD ≥ h(t)(1 − cos ωt)` by decreasing h and positive
  sine. Hence `C′ ≤ h(t) cos ωt` in this interval. At T each mode
  contributes negative C. There is exactly one zero in the second
  quarter. Bisect there. The peak equals D at that time.
* At any interior maximum in the second half C must again vanish.
  For `0 ≤ u ≤ T`, D(T + u) is the difference of the decayed first
  half response and D(u). Both are nonnegative and bounded by the
  first half peak. At the full period each mode contributes
  `A(1 − exp(−2aT))/(a + jω)` with A, a positive. At T the factor
  in parentheses becomes `−1 − exp(−aT)`. Both component magnitudes
  of the sum are larger at T. This also rules out the last endpoint.

Increasing R subtracts a source equal to the added resistance times the
new current. On the first half sine that current is positive, so convolution
with the old h can only reduce D. The worst peak therefore occurs at
minimum R. Steady output falls with R because the remaining input
impedance has positive real part and the load voltage per primary ampere
is fixed. These arguments require the stated linear RL circuit.

## What the measurements cannot determine

Here are two possible initial states for the **same nominal 1.1 Ω, 4 Ω**
circuit. Give both states an assumed continuous, piecewise-linear core
law. With currents entering the marks, define

```text
x  = ip + 0.5 is
λp = 2 mH ip   + λ
λs = 0.5 mH is + 0.5 λ
λ  = λretained + 98 mH x                up to |λ| = 80 mV·s
dλ/dx = 1 mH                            beyond the knee
```

Both states reproduce **every small-signal terminal measurement** above
for the two-winding device. The additive constant disappears from the
voltage derivative. Even the integral of v(p) gives a change in λp,
including leakage. Setting a nonzero initial winding current would change
the electrical initial conditions.

* **Zero retained linkage.** Summing the three mode magnitudes in
  `98 mH x` bounds |λ| by 67.581 mV·s at every phase. This core stays
  below the knee and the linear prediction holds.
* **+55.5 mV·s retained.** Close at the positive voltage crest. The knee
  occurs at x = 0.25 A, 2.819284 ms after closure. Continue the two
  currents through that point with the smaller slope. The primary
  must reach **1.49 A by 3.5 ms**.

To check the continuation, suppose ip stays below 1.49 A until 3.5 ms.
Throughout this interval the source exceeds R times that limit. The
winding equations give
`(1 + μ/P + 0.25 μ/S) x′ = (v − R ip)/P − 0.5 Q is/S`,
where P and S are the two leakage inductances and μ is the positive
core slope. Starting at zero, is cannot rise above zero since
`S is′ = −Q is − 0.5 μ x′`. Thus x keeps increasing. The continuation
remains valid and gives 1.49156 A at 3.5 ms, contradicting the assumption.

This is a mathematical counterexample evaluated outside Mirch.
It models one excursion and supplies no hysteresis cycle or loss data.
For an inrush decision obtain the large-signal linkage versus exciting
current, its dependence on prior excitation and temperature, and a range
of retained states. Compare against loaded switching measurements with
known closing phase and source impedance.
