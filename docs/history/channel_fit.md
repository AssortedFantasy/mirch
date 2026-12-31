# Channel fitting case histories

> Historical evidence. Timings, solver choices and failures refer to the
> revisions tested. See the [current guide](../../tests/channel_fit/README.md) before replaying.

## Recovering two resonances and a stepped line

On base `9b484b9`, the Yocto 32 and 33 sweeps passed sampled passivity
but the automatic rational approximations failed gain certification.
With the physical search the original one-port yielded a 5 pF shunt and
20 Ω and 100 Ω motional arms. The original two-port yielded 50, 25 and
75 Ω lines with delays of 200, 300 and 250 ps. Worst withheld absolute
S errors were 5.84 × 10⁻¹³ and 7.08 × 10⁻¹⁴, respectively.

The [regression](../../tests/channel_fit/physical.py) changes both networks and uses a 60 Ω
reference. It compares the emitted circuit at 200 other frequencies
against the parallel admittance and an independent reflection series,
respectively. For the stepped line a transient also checks the 670 ps
flight and first plateau against the product of voltage transmission
factors. Changing one withheld measurement to another passive value
must stop synthesis. These tests cannot disambiguate propagation
times separated by one full turn at every sample.

## Skin loss and the first reflection

On base `9b484b9`, Yocto 20 reported failures fitting 5 cm and 20 cm
traces through 20 GHz. Inverting the DC and 200 MHz chain matrices
identifies 0.25 Ω, 17.5 nH and 7 pF for the shorter line plus
(1+j)1.25 Ω at 100 MHz increasing as √f. The longer line scales each by
four. Both sweeps have near-zero DC leakage while the positive-frequency
data imply 5 µS and 20 µS. A literal jump in G at DC is inconsistent
with a continuous extension. The passive fit preserves DC and includes
the discrepancy in the reported errors.

With `--ohms 50 50 --max-error .01` and no fixtures, the 32-cell
and 128-cell fits gave worst withheld S errors of 0.00180 and 0.00134.
Native `ports` compared against the inferred continuous line at 200
midpoints from 50 MHz to 19.95 GHz gave 0.00182 and 0.00290 or less.
The [regression](../../tests/channel_fit/physical.py) changes the impedance, length, skin
coefficient and leakage and checks the emitted network on a new grid.

Yocto 20b requested 700 ps of matched fixture at each end. Removing
those fixtures would advance each reflection by 1.4 ns. For a matched
high-frequency impedance, the inferred skin law perturbs the near-end
reflection by a term proportional to 1/√s as real s grows. This gives
a response immediately after launch and rules out the assumed pure
delay in reflection for that law. The samples alone cannot identify a
unique causal extension. The original fixture request still fails.

Transient cost remains a limitation. With 50 Ω terminations and a
2 V ramp at 50–100 ps, the short-line output stayed at zero at 390 ps,
10 ps before the expected first arrival. A run to 500 ps with 5 ps
maximum step took 99,240 steps. The corresponding long-line run to
1.55 ns exceeded a 15 s check.

### A single decade above DC

Yocto V8-21 has 2 Ω, 25 nH, 10 pF and (1+j) Ω of skin loss at
100 MHz, with DC and 21 measurements from 100 MHz to 1 GHz. On base
`9cc8025` the least-squares skin fit needed a negative resistance.
The automatic rational model met the 0.01 error budget with just
0.000103 worst withheld error. Yet a 2 V ramp from 50 to 100 ps
between 50 Ω terminations gave 344 mV at the receiver at 540 ps.
The expected first arrival is 50 ps + √(LC) = 550 ps.

If a branch weight is nonpositive, use the integral of z/(z+t²) from
zero to infinity, equal to π√z/2 for z = jf/fmax. A tangent substitution
and midpoint rule give eight terms with positive weights and negative
real poles. The [check](../../tests/channel_fit/physical.py) recovers 500 ps in two cells.
Worst withheld S error is now 0.00435 or less. Against the continuum
reflection series at 200 unseen frequencies, the emitted deck missed
by at most 0.00439 and gave zero volts at 540 ps. The waveform beyond
first arrival remains unverified. Removing 250 ps per port still
advances reflections and fails. A separate 500–800 MHz sweep
includes actual 40 ps and 130 ps fixtures and recovers the same flight.

### Dielectric relaxation and the front

For a uniform line with series impedance Z and shunt admittance Y,
the off-diagonal chain entries obey BY = CZ. The common propagation
factor cancels. Given Z from DC and the first training frequency,
fit Y = G + sC∞ + sΔC/(1+sτ) after clearing the denominator and
the common transmission factor. Require positive capacitances and
relaxation time. Check the full distributed law against every positive
training point before approximating it with passive cells.

In the [check](../../tests/channel_fit/physical.py), take 1 Ω, 25 nH, 10 pF, (1+j) Ω of
skin loss at 100 MHz and another 0.4 pF with a 5 GHz corner.
A ramp beginning at 50 ps cannot arrive before 550 ps because the
series RC relaxation tends to a resistance at high frequency.
With DC through 6 GHz in 100 MHz steps, the rational fit on `d643c49`
gave 50.62 mV at 540 ps. The eight-cell fit gave 0 V and worst
absolute S error below 0.00895 at 60 additional midpoints.
A second case changes C∞ to 7 pF, ΔC to 1.3 pF and τ to 95 ps.
Finite samples cannot establish a unique delay. Refit the original
measurements to replace a previously emitted rational model.

## Can the receiver switch before flight?

Use a uniform 10 cm line with R = 50 Ω/m, L = 250 nH/m, G = 1 mS/m
and C = 100 pF/m. A 2 V ramp from 100 ps to 200 ps drives a 50 Ω
source and load. With these constant parameters the wave front takes
length × √(LC) = 500 ps. The receiver must see zero at 599 ps.
Ask for absolute complex scattering error below 0.001 through 1 GHz.

The [check](../../tests/channel_fit/check.py) with simulator base `47fcc29` found the following.
The separate 61-point sweep measures the emitted circuit against a
front/back reflection series at 3 MHz through 999 MHz.

| Method | Sections | Worst S error on separate sweep | Voltage at 599 ps | First 0.5 V |
|---|---:|---:|---:|---:|
| Split delays | 4 | 0.00088433 | 0 V | 652.680 ps |
| Lumped π | 64 | 0.00029845 | 35.846 mV | 651.062 ps |

The ramp has substantial content above 1 GHz. The π model wins on this
frequency grid yet violates the flight-time prediction. A finite lumped
ladder can have a response arbitrarily soon after launch. The split model
has a delay on every forward path. Its reflections are concentrated at
discrete points. Check convergence of those reflections and of the actual
decision against a finer model.

### Derivation

For total series impedance Z and shunt admittance Y, the telegrapher
equations give the chain matrix exponential with off-diagonal generator
entries Z and Y. Its diagonal is cosh(√(ZY)). The off-diagonal entries
are Z and Y times sinh(√(ZY))/√(ZY). The generator is the sum of a
lossless propagation part and a static loss part. For n sections apply
a half propagation step, a full static step and a half propagation step,
then repeat. Adjacent half flights combine. When R/L = G/C the generators
commute and one such step is exact. Setting G to 20 mS/m gives this
case on the same trace. The emitted model delivered 0.904837418 V,
as predicted by the 1 V launch times exp(−0.1).

For each loss step with resistance r and conductance g, put k = √(rg).
A series resistor r sinh(k)/k with shunt conductance g tanh(k/2)/k at
each end has the exact static matrix. Take limits at zero. The lumped
alternative uses series R and L and half the section C and G at each end.
All elements are passive. Compare powers of each section matrix at DC
and a uniform grid of at least 128 intervals, at least 32 intervals per
lossless phase turn. Only sampled errors are checked.

## What if the line drives a clamp?

Keep the 10 cm RLGC line and replace the matched drive and load with
the [diode clamp fixture](../../tests/channel_fit/shunt.cir). Even four split sections stressed
the nonlinear solver. The run stopped with `E_STEPS` at 1.188 ns.
Multiple delays constrain the adaptive grid with arriving history knots.
The 64-section π model reached 4 ns and gave 0.718560 V at 1.5 ns.
That sample is not a validated prediction of the distributed line.
Replay both with the following optional experiment.

```sh
PYTHONPATH=python python3 - <<'PYTHON'
from pathlib import Path
import subprocess
from mirch.channel import rlgc

drive = Path("tests/channel_fit/shunt.cir").read_text().split("T1 ")[0]
for method in ("split", "pi"):
    line = rlgc(length_m=.1, r_per_m=50, l_per_m=250e-9, g_per_m=.001,
                c_per_m=100e-12, ohms=50, max_hz=1e9, max_error=.001, method=method)
    deck = line.subckt("cable") + drive + """X1 a b 0 cable
.tran to=4n rtol=1e-5
.measure far v(b) at=1.5n
"""
    print(method, line.sections, flush=True)
    subprocess.run(["out/mirch", "-"], input=deck, text=True, timeout=30)
PYTHON
```

## Does a passive sample grid guarantee a passive fit?

The [existing delayed fixture](../../tests/touchstone/README.md#can-a-passive-channel-hide-a-delay-error)
has 1 ns flight and a 100 ps low-pass time constant. The fitter recovers
100 ps. Running the emitted circuit at all 2,000 previously unseen
midpoints gave worst absolute S error 1.93 × 10⁻¹⁵ or less. The first
implementation used separate incident and outgoing voltages and failed
`E_RESIDUAL` at 5 MHz on a perfectly matched port. Keeping V and ZI
as in the AC reader resolved the cancellation.

A 2 V Thevenin ramp lasting 80 ps launches a 1 V ramp. Starting 1.5 ns
after zero, the receiver sees the exponential step averaged over the
ramp duration. After the ramp, the remaining fraction is
`exp(−t/τ) expm1(0.8)/0.8` for t measured from the first possible
arrival. The simulated half crossing was 0.43 fs later than this
prediction. These errors belong to this synthetic example.

Sampled passivity can miss a peak. The response
`2/(1 + s·10 ps) − 2/(1 + s·100 ps)` passes at the seven file frequencies
but exceeds 1.6 at 5 GHz in a gap. The following all-frequency bounds
reject this fit. They use the reader's 10⁻¹² gain allowance for roundoff.

* For S = D + Σ Rk/(1 + s Tk), the scalar factors lie on circles of
  center and radius 1/2 on the imaginary axis. Bound the operator norm
  by the center norm plus half the sum of residue norms, or by the norm
  of the entrywise magnitude envelope. Repeated squaring of AᵀA and
  taking roots of the infinity norm gives upper bounds on ‖A‖₂.
* For a tighter check expand SᴴS into partial fractions. Put
  Pk = Rkᵀ S(1/Tk), xk = ω Tk. The contribution beyond DᵀD is
  Σ [(Pk + Pkᵀ) + j xk (Pk − Pkᵀ)] / (1 + xk²).
  Sort by increasing Tk. The real part is a convex combination of
  DᵀD and its successive prefix sums with Pk + Pkᵀ, because the
  weights 1/(1 + xk²) are nonincreasing in k and lie in [0,1].
  Bound the largest eigenvalue at every vertex by Gershgorin's theorem.
  Add half the sum of the skew parts' infinity norms to bound the
  imaginary contribution. This also accepts a product of two low-pass
  factors whose opposite-signed residues defeat the first bounds.

Both are sufficient tests in exact arithmetic. The implementation uses
floating point, with 50-digit decimal arithmetic for the second check.
Known delays are unitary at real frequencies. Gain bounds cover all
coherent port drives. They do not establish that the measured network
has the fitted delay or high-frequency response.

### When the lossless excitation changes with frequency

A 50 Ω series resistor and a 5 pF shunt capacitor between matched
50 Ω ports give one pole at (50 Ω ∥ 100 Ω) × 5 pF = 166.667 ps.
At any frequency, a coherent drive can null the resistor current.
The required relative phase varies with frequency. On base `fb42859`,
the circle and power bounds reached only 1.155 on a rounded sample
grid and the matrix subdivision check exhausted its budget.

For one real pole, an inconclusive gain bound now falls back to
the derivative state certificate. For up to four ports the exact
polynomial test below uses Sylvester's criterion directly. For two ports,
the first diagonal entry and determinant of the Hermitian deficit must both be positive.
These are even scalar polynomials in frequency. Subdivide their
Bernstein controls in squared frequency, retaining cancellation
between the diagonal product and squared off-diagonal magnitude.

In general each leading principal determinant must stay positive.
Write the matrix in powers of q = jx with real coefficients and expand
the determinants along their last rows, reusing minors. A principal
determinant is real for every imaginary q, so odd powers cancel and
q² can be replaced by −x². The number of column subsets grows
exponentially. Above four ports the matrix test remains in use.

The four-port check maps four inputs into one output with gains
(1, 1, h, −h)/2, h = (1 − s·200 ps)/(1 + s·200 ps). The coherent
gain is exactly unity, though its maximizing direction rotates.
A separate resonant fixture reaches gain 1.1 between samples at
505 MHz, while any three of its inputs give gain below 0.953.

The [check](../../tests/channel_fit/check.py) generates three independent chain matrices and
tests the emitted subcircuits at 64 new frequencies from 3 to 997 MHz.
Run the command above with `--report` and inspect `passive`.

| Circuit | Automatic order | Worst absolute complex S error |
|---|---:|---:|
| Series R and shunt C | 1 | 3.38 × 10⁻¹⁶ |
| Two 25 Ω and 5 pF sections | 2 | 3.34 × 10⁻¹⁶ |
| Coupled 1 µH windings, k = 0.95, 5 Ω per winding, 5 pF shunt | 3 | 3.06 × 10⁻¹⁵ |

Changing the first withheld sample on the transformer must fail
validation. The high accuracy here depends on exact low-order synthetic
measurements.

### When the measurement spans less than one octave

Run `python3 tests/channel_fit/check.py out/mirch --report` and inspect
`narrow`. The [check](../../tests/channel_fit/check.py) varies the losses, capacitances and grids
from the Quetta examples that failed on `e749ae1`. Compare the emitted
circuits against independent formulas on 600 new linear frequencies.

| Synthetic two-port | Prediction | Worst absolute complex S error |
|---|---|---:|
| Two crystal arms, 9.94 to 10.06 MHz | Cascade two normalized series impedances around a shunt admittance | 1.01 × 10⁻⁷ |
| Four coupled tanks, 910 to 1090 MHz | Replace the center capacitor by zero or twice its value for even or odd drives | 4.48 × 10⁻¹¹ |

Only the tank example supplies DC. Its shunt inductors short both
ports. In the crystal example, the assumed limits are open ports at DC
and shorted ports at infinite frequency, before artificial loss.
A narrow sweep cannot establish either limit.

If ordinary fitting fails, fixing both limits removes two unknowns
per numerator. For a denominator D with constant term one, set
N₀ = S(0) and Nₙ = S(∞) Dₙ. Project out only the intermediate powers
when fitting D. In the rounded derivative states the last coefficient
of the response relative to DC is S(∞) − S(0). Subtract this contribution
before refitting the remaining coefficients. The search compares
training errors across the open and short alternatives and applies
the same stability, coherent gain and withheld tests.

A counterexample guards this fallback. Between two samples the even
drive of a synthetic channel has gain 1.25 at 10.001 MHz. Each individual
column has norm below one there. An order-four fit resolves the active
mode to about 10⁻¹² training error. A passive order-two fit with open
limits at both ends misses the measured entries by at most 0.020.
At a 0.03 budget this could conceal the peak. Require an endpoint
candidate's training error before scaling to match the best residual
seen, allowing a floor of 10⁻⁷ for the small loss correction. This
rejects that example. A different unmeasured peak can still evade
detection. No sample-only method can exclude arbitrary hidden modes.

### Separate poles for opposite drives

Ronna 10 and 21 exposed different limits of the shared denominator on
`afbe1b5`. The four-arm quartz ladder has closely spaced resonances in
a 40 kHz window around 10 MHz. The fit missed the training budget.
The six-tank bandpass filter has fourteen independent storage states
and no candidate through order twelve passed both fit and gain checks.

Both networks are symmetric about their centers. Let H have rows
(1, 1) and (1, −1). With equal references and the known fixture
delays removed, H S Hᵀ / 2 is diagonal. Its entries are the reflections
for equal and opposite drives. Identify each with the existing
single-denominator solver. This separates nearly coincident poles
of different modes and lets each mode use up to twelve states.

The [emitted circuit](../../python/mirch/_channel_states.py) drives the
two chains with H(V+ZI)/2 and combines their outputs with Hᵀ. The signs
and halves are exact. Since H/√2 is orthogonal, the larger of the two
all-frequency gain bounds covers every coherent two-port drive. Any
loss correction applies to both modes. Certify the rounded gains and
check the reconstructed four entries on training and withheld data.

Run `python3 tests/channel_fit/check.py out/mirch --report` and inspect
`symmetric`. The [check](../../tests/channel_fit/check.py) changes the losses and capacitors,
then multiplies the original chain matrices without splitting the
circuit into modes. Compare the emitted subcircuits at 600 new
frequencies in each band.

| Circuit | Identified orders | Worst absolute complex S error |
|---|---|---:|
| Four 21 Ω quartz arms, 9.99 to 10.03 MHz | 5 and 5 | 1.52 × 10⁻⁹ |
| Six 4.1 kΩ tanks, 700 to 1300 MHz | 7 and 7 | 9.84 × 10⁻⁹ |

The quartz ports are open at DC. In the second circuit the input
capacitors block DC, leaving an 8 MΩ shunt on each port. Expect
reflection (8 MΩ − 50 Ω)/(8 MΩ + 50 Ω) and zero transmission before
the reported 10⁻⁸ gain reduction. A matched attenuator on only one
quartz port breaks the symmetry. The general shared-state realization
must then agree with the asymmetric circuit at 160 extra frequencies.
Replacing only the first withheld
matrix by zero must separately fail validation. A noisy measurement
may hide symmetry, and narrow-band agreement cannot establish DC or
accuracy between samples.

### Predicting the upper band edge

Run `python3 tests/channel_fit/check.py out/mirch --report` and inspect
`edge`. These analytic fixtures reproduce two failure modes on
`7e7b02a` exposed by the Yotta gauntlet.

* A 10 Ω series resistor drives a shunt 1 µH inductor in series with
  1.5 Ω ∥ 1 nF. On a 100 kHz to 100 MHz sweep the default real pole
  comes within 0.000117 but has coherent gain above 1.00006 at infinity.
  Fixed `--order 1` also fails the gain check. Order two recovers the
  passive response within 10⁻¹².
* A 150 ps matched line has a 5 Ω series resistor and 500 Ω shunt at
  each end. At each 50 Ω interface the outside reflection is r =
  0.01/2.21, the inside reflection is −r and transmission is t = 2/2.21.
  With p = exp(−s·150 ps), sum the multiple reflections to obtain
  S21 = t²p/(1 − r²p²) and S11 = r(1 − p S21).

Sample the line at 51 logarithmic frequencies from 1 MHz to 5 GHz and
set the error budget to 0.02. Training ends at 4.217 GHz. Order three
misses the 5 GHz withheld point by 0.0413 despite training error below
0.0056. Refitting without the final two training frequencies predicts
those two points with worst error 0.239 for order three and 0.00188
for order six. The automatic fit selects six. Its emitted subcircuit
misses by at most 0.00201 on 151 separate linear frequencies from
2 MHz to 4.999 GHz. Replacing just the 5 GHz measurement with order
three's prediction makes fixed order three pass. The automatic fit
still fails validation, guarding against retries on withheld data.

The fitted transmission has a direct term near 0.306. The physical
line has no response before 150 ps. This sampled agreement cannot
validate the arrival time of an edge.

### When eight poles are insufficient

On `e749ae1` the automatic search stopped at eight poles. A lossless
ladder with five unequal series inductors and five unequal shunt
capacitors generally needs ten. The `high_order` check multiplies the
ten chain matrices independently and compares the exported circuit at
151 new frequencies. The initial search reaches order 12. Higher
orders can still be ill-conditioned, particularly with sparse sampling.

A nearly lossless fit can slightly exceed unit gain off grid. With
unknown DC, try contracting a close fit first by √ε for binary64, then
by 10⁻⁷, capping each at one tenth of the requested error. This adds a
small **artificial loss**. Recheck the actual rounded coefficients
over all frequencies and measure errors after contraction. The test
uses transmission `g/(1 + s·2 ns)` with no reflection from 1 MHz to
1 GHz. At g = 1 + 10⁻⁸ the automatic fit reports the reduction and
the fixed order refuses. At g = 1 + 10⁻⁶ both the unscaled and allowed
scaled candidates are active at DC and the automatic fit must refuse.

### An asymmetric three-port diplexer

Run `python3 tests/channel_fit/check.py out/mirch --report` and inspect
`diplexer`. Quecto 05 has two different arms of three coupled tanks.
Six inductor currents and nine independent node voltages give up to
15 states. Series capacitors isolate all three ports at DC, predicting
S(0) = I. The 200 samples from 200 MHz to 3 GHz exclude DC.

On `8e1d370` the first candidate missed S11 by 0.503 at 214.07 MHz
and automatic search stopped at order 12. The worst training error of
order 12 was 0.04210. Order 14 meets the 0.02 budget at 0.004576, but
S22 approaches −1.05966 at infinite frequency. Even a single input can
then return more power than it receives. Order 15 passes the existing
stability and coherent gain tests. An extra pole is unresolved.

The [check](../../tests/channel_fit/check.py) computes both arm matrices in units of 50 Ω.
For each arm with chain matrix (A, B, C, D), set p = 1/(A+B),
q = (A−B)/(A+B), y = (C+D)/(A+B). Given common voltage v and
incident wave u at the far end, its outgoing wave is pv−qu and
its input current is yv−2pu. Sum the input currents at the common
node to solve for v. Change the second arm's three resistors from
200 to 215 Ω and insert a 2 pF series capacitor followed by a 100 Ω
shunt before the first arm to test a sixteenth independent state.

Fit the resulting synthetic data at alternating frequencies and check
all nine entries of the emitted circuits against the arm equations at
601 additional frequencies from 200.5 MHz to 2.9995 GHz. Errors are
absolute complex S differences. Replacing only the lowest withheld
matrix with zero must fail validation.

| Network | Order per input | Gain scale | Training | Withheld | Additional sweep |
|---|---:|---:|---:|---:|---:|
| Two arms | 15 | 1 | 3.60 × 10⁻¹³ | 4.32 × 10⁻¹³ | 1.84 × 10⁻¹³ |
| Extra RC and changed losses | 16 | 0.9999999851 | 1.49 × 10⁻⁸ | 1.49 × 10⁻⁸ | 1.49 × 10⁻⁸ |

Using `ports --touchstone` on the original circuit instead gave
4.03 × 10⁻¹³ withheld and 2.23 × 10⁻¹³ on the additional sweep.
For the variant, roundoff in the input changes whether a small
[artificial loss](#when-eight-poles-are-insufficient) is needed.
The certificate applies to the selected model. These results do not
establish accuracy on noisy inputs, outside the band or in transient.
The order-15 realization uses 45 capacitor states for three drives.
Trying orders 13–16 after the existing narrow-band and passive ladder
fits preserves smaller circuits such as the seven-section line below.

## Can a VNA sweep recover a resonance?

Run `python3 tests/channel_fit/check.py out/mirch --report` from the root.
The [replay](../../tests/channel_fit/check.py) generates 100 synthetic S
matrices, 10 MHz to 1 GHz in 10 MHz steps. There is no DC sample.
Only the even multiples of 10 MHz enter the fit. It must predict the
lowest frequency as well as the other withheld points.

A series 100 nH inductor and 1 pF capacitor between 50 Ω ports have
Z = sL + 1/(sC) and S21 = 100 Ω / (100 Ω + Z). Expect f0 = 1/(2π√(LC))
and Q = √(L/C)/100 Ω. The fit recovered **503.292121 MHz and Q = 3.162278**.
At DC the capacitor blocks the path and reflects both incident waves.
The fit recovered the identity matrix to within 10⁻¹². This synthetic
model is known beyond its sampled band, so the check also challenges
the extension there. The emitted native circuit agreed with all four S
entries to 7.66 × 10⁻¹⁶ at 200 unseen points from 5 MHz to 1.995 GHz.

A 2 V source driving this series loop through 50 Ω into 50 Ω produces
a step response at the load of

```text
β = 100 Ω / (2 L)
ωd = sqrt(1/(LC) − β²)
v(t) = (100 V Ω)/(L ωd) exp(−β t) sin(ωd t)
```

Average this waveform over a 20 ps ramp to predict the receiver voltage
0.5 and 1.5 ns after ramp start. The native transient agreed within
0.263 µV at both samples, including the negative excursion.

Increase the source to 6 V and add a receiver diode clamp. The fitted
network reached 0.669690 V at 0.6 ns and −0.461842 V at 1.6 ns. For
seven samples, the largest differences from the physical series LC
circuit were 3.37 µV in Mirch, 0.39 µV in ngspice 47 and 14.50 µV in
Xyce 7.10.0. The external runs used a 0.25 ps maximum step. Include
them with `--references` or `--bin DIR`.

The same replay fits a second fixture with four unequal references,
four different delays and a 730 MHz coupled mode. All sixteen entries
at forty unseen frequencies agreed with the synthetic scattering
matrix to within 10⁻¹².

### Certifying the entire imaginary axis

Fit a common denominator by iteratively reweighted least squares. Scale
the imaginary frequencies by the highest training frequency. In each
of five passes, eliminate the real numerator coefficients of each
transfer by orthogonal projection, then solve for the two shared real
denominator coefficients. Weight the next pass by the reciprocal
magnitude of this denominator. Reject an unstable denominator and
require a conjugate pair. Refit the numerators at the final poles.

The fitted model gives S(jx) = N(x)/d(x) in normalized frequency x.
For g = 1 + 10⁻¹², test the Hermitian matrix polynomial

```text
P(x) = g² |d(x)|² I − N(x)ᴴ N(x)
```

The model has real coefficients, so x ≥ 0 suffices. Write P as a
polynomial with coefficient matrices Ck for k = 0 through 4. Substitute
x = t/(1−t) and multiply by (1−t)⁴. This gives a Bernstein polynomial
on [0,1] with controls Ck / choose(4,k). Positive definite controls
guarantee a positive definite polynomial by convexity. Otherwise,
bisect the interval by de Casteljau subdivision. Reject a failed
endpoint, or an unresolved test after 64 levels or 4,096 interval
visits. The [implementation](../../python/mirch/_channel_passivity.py)
uses rational values for the stored binary64 coefficients, an equivalent
real symmetric matrix and integer elimination. The certificate applies
to the fitted power-wave transfer. It excludes netlist rounding,
integration error and measurement uncertainty.

Two traps exercise the check. A 505 MHz mode permits a coherent gain
of 1.25 between two file samples even though each column norm stays
below 0.9. A second network exceeds unity away from its natural
frequency while DC, the natural frequency and infinity all pass.

### A bias that cannot be inferred

A constant forward gain 0.8 and a high-pass transfer with a 10 µs time
constant can fit the same samples within 0.002 across this VNA band.
Their forward DC gains are 0.8 and zero. Both are passive. The
[DC policy](../ports.md#if-the-vna-starts-above-dc) makes the
assumption explicit. The check also rejects a fitted gain of 1.1 below
the band even though all the file samples pass.

## Can a fitting error hide behind the circuit solver?

Change the central network to a 4 pF shunt. It sees two 50 Ω matched
terminations during characterization, hence a 100 ps time constant.
Transmission is H = 1/(1 + s·100 ps), reflection H − 1. Add 350 ps
and 650 ps matched fixtures. Connect a 35 Ω driver and 100 Ω load
with a diode clamp. Compare the fit in Mirch with the physical capacitor
and lines in each simulator, starting with 0.1 V source bias.

```sh
python3 tests/channel_fit/check.py out/mirch --report --references
```

To select the [reference binaries](../references.md) explicitly,
add `--bin DIR`. The [line harness](../../bench/line/check.py) uses a 0.5 ps maximum
step in ngspice 47 and Xyce 7.10.0. On 16 near and far samples through
2.24 ns of a 2.3 ns run, the largest absolute differences from the fit
were 2.00 µV for Mirch, 2.86 µV for ngspice and 19.23 µV for Xyce.

The original **4 ns run remains unresolved**. Replay
`out/mirch tests/channel_fit/shunt.cir`. Both the fitted and the
[physical circuit](../../tests/channel_fit/shunt.cir) stopped with `E_TIME_RESOLUTION` at
the base revision. A 2 ps maximum step did not fix it. The shorter
test verifies only the first pulse and initial reflections.

## Is matching enough?

The [eight-bit link](../../examples/python/channel.py) drives this
two-port at 2 Gb/s with a Level 1 CMOS inverter and samples a second
inverter. With the first strobe at 1.35 ns, the labeled opening is
1.666 V at 100 Ω and only 0.182 V at 50 Ω. In the latter case a nominal
zero still reaches 1.617 V. Even a positive opening can miss a fixed
0.9 V threshold. Moving the first strobe to 1.08 ns closes both eyes.
This finite pattern and teaching transistor model establish neither
a bit error rate nor a hardware margin.

### Several modes identified together

With `fit_touchstone(..., order=n)` each transfer uses a common
denominator D and its own numerator N, both degree at most n. On
the fitting grid, let q = jf/fmax. Fit D(q) S(q) = N(q) with D(0) = 1
using real coefficients and five iteratively reweighted solves. In each
solve, eliminate the per-transfer numerator terms by projecting away the
shared weighted polynomial basis. The remaining n unknowns determine D.
An unresolved order can indicate an extra pole or an inadequate grid.

Write D(s) = 1 + d₁s + … + dₙsⁿ in physical units and put d₀ = 1.
Store Tₖ = dₖ/dₖ₋₁ and refit the numerators for the rounded denominator.
One drive column uses n capacitor states. With u = ZI, incident voltage
a = V + u and states x₀ … xₙ₋₁,

```text
Tₖ dxₖ₋₁/dt = xₖ           k = 1 … n
xₙ = a − ∑(x₀ … xₙ₋₁)
xₖ(s) = dₖ sᵏ a(s) / D(s)
```

The outgoing voltage V − u is a weighted sum of these states and the
incident voltages. These are scaled derivative states. The time ratios
alone are **not** individual physical RC corners.

Positive coefficients alone do not imply stability. Check the complete
Routh first column with exact rationals. Then apply the [gain
test](../../python/mirch/_channel_passivity.py) above to a degree-2n
matrix polynomial, with deficit g² |D|² W − Nᴴ W N in voltage waves.
W is diagonal with the emitted port conductances. This tests the actual
binary64 gains after converting from power waves, before any simulation.
The test scales poorly with port count and order. A failed subdivision
budget is an inconclusive result.

On `77846b1` with this fitter, the matched channel

```text
S₁₁ = S₂₂ = 0
S₂₁ = S₁₂ = 0.66 / ((1 + 2q) (1 + 1.2q + q²))    q = s · 40 ps
```

gave worst absolute S error below 2 × 10⁻¹⁵ at 37 extra frequencies.
With a CMOS transmitter and matched receiver, all 34 receiver samples
agreed to within 40 nV of a separately wired buffered RC and series RLC
model. Both decks use Mirch. This checks the electrical realization but
does not establish a time-domain error guarantee. A second check uses
four unequal port references, four distinct fixture delays, a double
real pole and a conjugate pair. The refusal cases include a hidden
coherent gain peak and an unstable transfer of small magnitude.

### Inferring a long line

Use `fit_uniform_line` from [mirch.line_fit](../../python/mirch/line_fit.py)
with the same file and reference arguments as the
[CLI](../ports.md#a-long-uniform-line-measured-as-a-two-port).
The additional `max_flight_s` is an independent upper bound on √(LC),
where L and C are the total inductance and capacitance. Single-ended
ports share one return. The JSON `line` object gives the **totals** in
Ω, H, S and F. Length and per-metre values are not separately identifiable.

Take the 10 cm fixture above from DC to 20 GHz in 62.5 MHz steps. Add
independent uniform perturbations of ±0.0001 to real and imaginary parts
at positive frequency. Require a clean DC point. Using `61b0470` plus
the line estimator, the recovered delay was 499.99996 ps. The 32-section
network missed a withheld S entry by at most 0.000807. It agreed with
the unperturbed response to 0.000676 on a third grid. The 2 V, 80 ps
ramp started at 100 ps. The receiver was at 0 V at 599 ps and 0.94894 V
at 681 ps. These figures are sampled comparisons on synthetic data.

A uniform line has normalized chain entries A = D = cosh(γ),
B = Z sinh(γ)/γ, C = Y sinh(γ)/γ, with γ² = ZY. Convert DC and a point
in the first quarter turn from S to chain form. Invert the diagonal
on the principal branch. Keep the DC resistance and leakage fixed.
Fit positive inductance and capacitance directly against reflection
and transmission in both directions, expanding the band one octave
at a time. This avoids independent branch choices at each frequency.
The search can still converge to a poor local fit.

Subtract the worst training discrepancy of the continuous line from
the allowed error before choosing the split ladder. Check the ladder
against all the training and withheld data, including any supplied DC
anchor. A deliberately perturbed withheld point must fail. Physical
passivity comes from positive elements. Sampled accuracy requires a
separate check. The approach assumes constant integrated RLGC, preserves
a nonzero wave front with split sections, and cannot recover a missing
DC mode from a narrow window.

### Recovering a repeated section

A repeated series impedance Z followed by shunt admittance Y has
two useful identities. Remove the first Z and the remaining circuit
is symmetric under reversal. Its two open-circuit driving impedances
are equal. Adding back Z changes only the first. Likewise, remove
the last shunt and the remaining short-circuit driving admittances
are equal. In units normalized to the reference, this gives

```text
Z = Z11 − Z22 = 2(S11 − S22) / det(I − S)
Y = Y22 − Y11 = 2(S11 − S22) / det(I + S)
```

The section count cancels. Multiply through by the determinants
before fitting to avoid inversions near an open or short. The
resistive and reactive columns are orthogonal in the real least
squares problem. Require positive L and C and constrain R and G
to be nonnegative. Choose the count by cascading the resulting
chain matrices and testing every entry in the original port order.
A small training residual in a selected mode alone is insufficient.

For two exchange-symmetric lanes, follow the
[modal line model](../../python/mirch/coupled.py). Try every choice
of ends. Let H have rows (1, 1) and (1, −1). The modal voltages are
Hv/2. Terminal currents are Hᵀ times the modal currents. The total
terminal power is twice the sum of the mode powers. The emitted
circuit uses linear voltage and current sources for these maps and
nonnegative passive elements in the modes. A trial using algebraic
voltage-controlled current sources matched AC but stopped with
`E_STEP` at zero on the biased transient below.

Replay `python3 tests/channel_fit/check.py out/mirch --report` and
inspect `repeated`. On simulator base `e749ae1` the six-section
fixture has 1.4 nH windings with k = −0.22 and a 0.17 pF coupling
capacitor between 1.1 pF shunts. Expect modal inductances of 1.092
and 1.708 nH, and capacitances of 1.10 and 1.44 pF. Despite the
permuted file ports the fit recovered both modes. Across 107 new
frequencies the emitted circuit missed the physical pair by at most
3.16 × 10⁻¹⁵ in complex S. With a biased ramp and unequal loads,
three DC and transient voltage samples agreed within 0.92 µV. Both
decks use Mirch, so shared simulator errors remain possible. A single
changed resistor breaks the symmetry. The new shared-state fit must
capture that mismatch on the separate grid without using a repeated
ladder. Zeroing only the first withheld matrix must fail validation. A reversed
seven-section two-port separately tests the inferred DC transmission.

### Frequency-dependent series loss

For a two-port ladder the difference of the driving impedances still
isolates one series branch when its impedance varies with frequency.
Fit this branch as a rational function with numerator degree one
higher than the denominator. Multiply through by both the denominator
and det(I − S) to obtain a linear least squares problem. For one or two
distinct real negative poles, refit in the basis

```text
Z(s) = R + s L + Σ Rk s τk / (1 + s τk)
```

Each summand is a resistor Rk in parallel with an inductor Rk τk.
Require positive branch values and count each added inductor against
the training data budget. Passivity follows from the emitted circuit.
These few poles cannot be expected to describe arbitrary measured losses.

Replay `python3 tests/channel_fit/check.py out/mirch --report` and
inspect `skin`. On base `afbe1b5` with the extension, the eleven-section
check starts with a 1.5 Ω resistor in parallel with two series RL arms.
The parallel network should contribute 1/(1/1.5 + 1/0.6 + 1/2.8) Ω at DC
and 1.5 Ω in the high-frequency limit. The fitted circuit recovered
both limits. Its complex S entries agreed with direct chain products
within 5.85 × 10⁻¹⁵ on 91 extra frequencies.

### Multiple coupled traces

The reversal identities hold for entire blocks. Let N and F be the
near and far sets of ports, with corresponding traces in matching
order. In the complete short-circuit admittance matrix, YFF − YNN
is the final shunt. If that shunt is half size, add a copy of this
difference to YFF. Invert the resulting full admittance matrix. Then
ZNN − ZFF gives the series block. Neither identity requires the
capacitance and inductance matrices to share eigenvectors.

Try both end weights. Estimate each element from the median of its
values on the training grid. A small term can disappear in roundoff
when taking differences, especially near singular matrix conversions.
Drop normalized losses, magnetic couplings and relative mutual
capacitances below 10⁻¹². Test all S entries in the original order
after these choices. The emitted bus uses positive grounded and
mutual capacitors, coupled windings and nonnegative losses. Unit-ratio
ideal transformers preserve the differential port voltages and currents.

It is insufficient to check each winding pair separately. Write the
inductance matrix as D(I+K)D with D the diagonal of square roots of
self inductances and K zero on the diagonal. Use integer Sylvester
elimination on the binary64 values of I+K after subtracting 2⁻⁴⁰
from each diagonal. A three-lane check sets all pair coefficients to
−0.65. Every sampled matrix is contractive but the common-mode
inductance is L(1 + 2k) = −0.3 L. Recovery must fail. Setting every
coefficient to +0.65 gives positive energy despite the lack of
diagonal dominance, and the check recovers this bus.

Replay `python3 tests/channel_fit/check.py out/mirch --report` and
inspect `bus`. On base `afbe1b5` with the extension the permuted
three-trace example uses unequal RL and C, a half-size final shunt,
both signs of magnetic coupling and one pair of capacitive neighbors.
The emitted circuit agreed with the original on 79 additional
frequencies within 3.77 × 10⁻¹⁵ in complex S. A 1.2 V bias through
45 Ω and five 1.2 Ω sections into 120 Ω predicts 0.842105 V.
The bias and two switching samples, including −0.12918 V of crosstalk,
agreed within 84 nV. Both circuits use Mirch. Changing just the lowest
withheld matrix to zero must fail validation.

### Shared states from frequency differences

Run `python3 tests/channel_fit/check.py out/mirch --report` and inspect
`shared`. Starting from `e0ede08`, challenge the fit with four unequal
resistive, capacitive and inductive arms at a common hub. Expect nine
states from four inductors, four shunt capacitors and the hub capacitor.
The [check](../../tests/channel_fit/check.py) eliminates each arm analytically, leaving one KCL
equation for the hub. The resulting S matrix is diagonal plus a rank-one
correction. On 80 extra midpoints the emitted nine-state circuit agreed
with that formula to within 1.53 × 10⁻¹⁵ in complex S. Under unequal
loads and a biased ramp the largest of three voltage differences from
the actual RLC circuit was below 0.56 µV. Both transient runs used Mirch.
The fitted model took 56,286 SDIRK2 steps, 55,591 limited by its feedback
check. Automatic BDF took 1,145. The check allows 5,000 steps for the fit.
An [active control](../../tests/bdf/check.py) checks that the same method resolves
exponential growth from a 1 nV ramp.

Write q = sT with T chosen at the highest training frequency. If
S(q) = D + C(qI−A)⁻¹B, then

```text
(S(p) − S(q)) / (p − q) = −C(pI−A)⁻¹ (qI−A)⁻¹ B.
```

Take alternating training points as p and q. Combine the rows for p
and its conjugate to obtain a real state basis. With enough independent
excitations, pivoted orthogonalization of those rows spans samples of
X(q) = (qI−A)⁻¹B in unknown coordinates. Fit qX = AX + B and S = CX + D
by least squares. A known DC sets D after the solve. Large sweeps use
at most 320 divided by port count training frequencies for identification.
Every training point counts toward the error test. We require the last
accepted pivot to be at least 10⁻⁸ times the first and all remaining
pivots at most 10⁻¹⁰ times the first. The rank is an estimate.

For equal references the rounded voltage-wave gains and power-wave gains
are identical. Search for a symmetric storage matrix P using a bilinear
transform and doubling iterations on the discrete bounded-real Riccati
equation. The iteration is only a way to propose P. Round P to a dyadic
matrix and verify two strict inequalities on the original continuous
model by fraction-free integer elimination. Require P positive definite
and, for every nonzero state and input pair (x,u),

```text
g² uᵀu − (Cx+Du)ᵀ(Cx+Du) − 2 xᵀP(Ax+Bu) > 0.
```

For zero input this proves strict decay of xᵀPx. For sinusoidal drives
the last term is T times the derivative of xᵀPx and averages to zero,
bounding coherent gain by g = 1 + 10⁻¹². A failed search is inconclusive.
The check rejects an unstable model with small frequency response and
a narrow resonance at 512.5 MHz with peak coherent gain 1.1 missed by
the grid. The certificate applies to this realization. Finite samples
can still miss a physical resonance or a different DC limit.

### Distributed multiports

A transmission line can have an infinite sequence of modes. Its
frequency differences can decay smoothly through the rank threshold.
When exact recovery fails to establish a rank, start the real basis
with the output rows of S on the right training grid. For the
unregularized equations this puts S in the span of X and favors D = 0.
A freely extrapolated D can be active even with a tiny in-band error.
Project the divided differences off these rows, then pivot as above
until the residual row norms are at most 10⁻¹² times the first pivot.
Refuse unresolved fits and stop at 80 total states.

Approximation error near unit-gain modes can violate passivity. In the
least squares fit use (1 − εq)X in place of X on the right hand side,
keeping qX on the left. For exact data this realizes the substitution
q → q/(1 + εq). On q = jx the new argument has real part
εx²/(1 + ε²x²), which damps oscillations and leaves DC unchanged.
Choose ε as the smaller of 10⁻¹⁰ and 0.001 times the allowed absolute S
error. Reapply any DC anchor. The [integer storage test](../../python/mirch/_channel_storage.py)
still checks the rounded matrices for stability and passivity at every
frequency. Only a passing candidate reaches the withheld grid.

Run `python3 tests/channel_fit/check.py out/mirch --report` and inspect
`divider`. The three-port test connects two 69 Ω lines of 205 ps at the
input, bridges the outputs with 110 Ω and pads each port with 2.5 Ω.
At DC all three internal nodes coincide. The lossless common mode has
unit gain. The prediction diagonalizes the output bridge using even and
odd combinations and solves the remaining two-by-two system. Starting
from `9b484b9`, the emitted circuit agreed with this calculation within
7.96 × 10⁻⁹ in absolute complex S at 133 additional frequencies from
101 MHz to 4.699 GHz. Incorrectly removing half the through delay from
each port advances the immediate reflections and the fit is refused.

The original Yocto reports 11–13 used a four-stub line, Wilkinson
divider, rat-race and branch-line hybrids and a coupled pair. Without
fixture removal these took 75, 34, 48, 40 and 40 states respectively.
Against the original circuits on 203 additional linear frequencies per
network, the largest absolute S discrepancy was 1.42 × 10⁻⁸. Those
comparisons share the simulator. Dense state matrices can be expensive
in transient. These frequency checks establish neither transient
accuracy nor the correct extrapolation outside the sampled band.
