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
  Independent DC sources work too. Use the two exact axis frequencies
  for `mix`. A `tone` can drive **any retained positive integer harmonic**
  of either axis. For coherent 2 and 3 MHz drives, set `.hb freq=1Meg
  harmonics=3` and use two sources. The phase argument belongs to that
  harmonic. The parsed frequency must equal the integer times the axis
  frequency exactly. Mirch rejects detuned or out-of-range drives.
* Omit both `freq2` and `harmonics2` for one tone. The signed indices
  select k × freq + l × freq2, each defaulting to zero. Return DC directly
  and other modes as **peak** phasors with exp(+jωt). Choose `real`, `imag`,
  `mag` or `phase` in degrees for a voltage, voltage difference or branch
  current. Reversing both indices conjugates the result.
* `samples` sets a minimum quadrature grid on each driven axis. FFT
  sizes round up to powers of two. Raise `harmonics` independently of
  `samples`. Keep refining orders until the requested results stabilize.
  `rtol` defaults to 1e-5. Newton targets a maximum per-coefficient
  residual and correction of 1e-4 × rtol in [local units](#current-scales).
  A doubled grid may leave up to eight times these tolerances, using the
  last Jacobian to estimate the correction. This tests quadrature on the
  retained modes. Omitted modes can still affect a spur.

### Does the requested spur move with harmonic order?

Nonlinear HB with measurements repeats the solve with two more harmonics
on each driven axis. This includes the next odd mode of a symmetric clipper.
The larger solve starts from the requested orbit with zeros in the added
modes. It includes charge and flux, and recovers passive nodes and branch
currents before comparing complex peak phasors. This works even if a
large DC term would hide changes in the total current power.

A phasor shift exceeding 2% of the larger magnitude plus a numerical
floor returns `E_HB_ORDER`. The floor is max(1e−9, 8e−4 × rtol) times
1 V, 1 mA or 1 K according to the probe. This screens gross changes.
It cannot bound the error of either order. Small shifts can accumulate,
a weak spur can sit below the floor, and a real or imaginary component
can be much smaller than the whole phasor. Refine further before making
a close decision.

The auxiliary solve allows 1,024 coupled real coefficients after port
reduction. JSON `stats.hb_order_probe` reports `compared` or the error
code that prevented comparison. For example, `E_HB_COLLISION` can occur
when only the larger rectangle has coincident frequencies. In that case
the requested projection remains available and `--explain` warns that
the comparison was unavailable. An order failure in either solve rejects
the result. Counters include the cost of the additional solve.

In [the dual storage regression](order.py), the capacitor voltage in
volts and inductor current in milliamps both obey
(1 + 6x²) dx/dθ = 3 cos θ − x. Order 3 gives 129.242 − j50.582 mV
for the third harmonic of the measured voltage. Order 5 moves it to
143.629 − j52.347 mV. Using 128 phase samples still rejects order 3.
Order 63 agrees with a separate RK4 integration within 1 nV at
149.509 − j52.264 mV. A second test solves a cubic load line directly
at each pair of phases and checks a weak signed mixing product.

**Keep weak drives at a null.** With two opposed 1 A tones at ±90°
and a 1 fA in-phase tone in parallel on 1 TΩ, the voltage is 1 mV.
Direct sine and cosine evaluation had left 122 µV of false response.
Mirch now reduces each angle around the nearest exact quadrant and
compensates current summation in each Fourier coordinate. The
[check](check.py) varies the opposing phases and the order of sources.
A null between different circuit paths still depends on the accuracy
of the network solution.

## How the computation scales

Each independent phase has its own Fourier axis. Moving the RF from
101 MHz to 100.01 MHz changes the common period from 1 µs to 100 µs.
The MOS example at orders (7, 2) used **81,920 nonlinear phase samples**
for the requested solve and 237,568 including the order comparison. The number of grid points depends on the waveform.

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
  from the first step. The [damped retry](#stored-charge-and-strong-drive)
  can begin immediately on an extreme prediction. Mirch compensates
  linear sums and state updates, then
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

## Memory on a dense phase grid

Two-tone Newton [sweeps one row](../../src/rf/fourier.hpp) of first-axis
phases at a time. After stamping, only first-axis indices −2h through 2h
can enter a slope convolution at order h. The refinement check instead
keeps −h through h and the Nyquist images of 0 through h. The second FFT
still uses all phases for each such index. Surface extrema and gate power
accumulate before the row is reused. The limits remain 1,048,576 samples
per evaluation and 8,000,000 complex slots for the sample arrays.

Run `python3 tools/test.py rf` for the [large_grid test](check.py).
At `8e1d370` this pair of triode MOS devices exceeded derivative storage
on the first 512 × 512 grid. The product term
β × 20 mV × 10 mV / 2 predicts opposite 1 µA peak mixing currents at
1 MHz and zero at the common source. Both phasors agree within 1 aA.

On Quecto 04, the four-device BSIM4 mixer with body resistance, the
final 1024 × 256 refinement uses 338,688 slots for 21 nonlinear pins,
down from 16,515,072. At (−1,1) the 10 MHz `ifp` voltage is
929.963 + j1448.689 µV peak, opposite to `ifn`. Exchanging the two axes
and measurement indices moved the phasor by less than 5 aV. Harmonic
truncation remains a separate question. At RF order 2, increasing LO
order from 5 to 7 moved the phasor by 1.33 µV.

## Ideal supply paths in reduced HB

Holding nonlinear port voltages fixed in the interior solve can create a
spurious ideal voltage loop. At DC an inductor from a voltage rail to a
port has a known voltage but an unknown current. Keep one branch current
in Newton whenever a path of independent voltage sources and inductors
closes between fixed nodes, including ground. Try reduction even when
less than half the rows can be eliminated if the full system exceeds the
2,048 coefficient reduction threshold. A real loop of ideal sources still fails.

Run `python3 tools/test.py rf` for a square-law check. The saturated MOS
in [port_constraints](check.py) draws 231.25 µA DC and 25 µA peak at
the difference frequency. At −3 MHz a 100 nH series inductor gives
+j47.124 µV at the drain. The test checks both branch currents and that
phasor after reversing the declaration order and inserting an ammeter.

The [BiCMOS cascode](../ronna/cases/24_bicmos_cascode_hb2_E_SINGULAR.cir)
failed with `E_SINGULAR` at `afbe1b5`. With the Vdd–Ld path handled,
`out/mirch-models` reduces 19 × 121 coefficients to 10 × 121. Probe
`v(d2)` at (1,0), (0,1), (2,−1) and (−1,2). The two carriers measure
34.43208 and 34.09711 mV peak. The two third-order products measure
4.72460 and 4.95994 µV peak. Changing both orders from 5 to 4 or 6
moved each complex result by less than 22 fV.

For a time-domain check, replace both `tone(b a f 0)` drives with
`sin(b a f 0 0 90)` and select BSIM4 4.8.3 to match Mirch's version
mapping. Both engines warn about the same source and drain conductance
resets. In ngspice 47 use `.options interp reltol=1e-6 abstol=1e-12
vntol=1e-9` and `.tran 0.25p 150n 50n 0.25p`. Project the 400,000
uniform samples over the 100 ns beat period as twice the mean of
V(d2) × exp(−j2πft). The four complex voltages differ from HB by at
most 0.0019% relative. Doubling the step and output spacing to 0.5 ps
moved them by up to 0.004%. An initial 0.5 ps run with tighter
tolerances (1e-7, 1e-15 and 1e-10) failed near startup at Vb2.
This checks reduction and finite-order balance on shared model laws.

## Behavioral sources

A boundary comparing an affine voltage difference with a constant can
use the same crossing search as [MOS switches](#would-a-10-na-third-harmonic-limit-pass).
This includes `limit((v(g)-.399)/1000,0,1m)`. With a 400 mV cosine at
5.625°, both 16 and 32 uniform phases missed its conducting window at
`d643c49`. Integrating over the conducting arc gives the third harmonic
of the supply current as −28.593 − j8.674 nA. The [limiter test](regions.py)
checks the complex coefficient, swapped bounds and a passive interior.
Other controls, including nonlinear thresholds, can still require a
finer phase grid.

A loaded two-tone limiter in the same test exceeded the phase budget
at (3,3). With boundary panels, the two-tone projection converges
but increasing the order still moves the third harmonic. At (5,3)
the 95 MHz spur is 15.126 mV. Increasing to (7,5) moves the complex
phasor by just 3.0% even though the magnitude at (5,3) is 7.0% high.
This case exposed a miss with a 5% order screen and motivated the
2% screen above. At (13,3) HB gives 14.107 mV and integrating the
load equation with RK4 gives 14.133 mV. Run `python3 tools/test.py rf`
to replay the analytic and time-domain comparisons.

For a cosine tone at 1 MHz, `100n*ddt(v(in))` leads the input by 90°
and has zero DC. At 1 V peak the fundamental is **+j 0.628318531 V**.
The parser applies the chain rule to a nonlinear expression. HB puts
each primitive rate equation `z − jωu = 0` directly in the linear part
of the Fourier solve, using the signed frequency of each mode. Two
separate FFTs of the rate and voltage had left roundoff proportional
to frequency in the residual. This stalled Newton on Quetta v2 cases
16 and 17 at `e749ae1`. The [check](check.py) also adds a DC offset
large enough to hide the entire swing in a binary64 time sample.

For case 17 a 1 kΩ drive feeds 100 pF at x, with 5 kΩ feedback from
`y = 0.5 tanh(2x) + 100 ns dx/dt`. Substitution into KCL gives
`80 pF dx/dt = (Vin − 1.2x + 0.1 tanh(2x)) / 1 kΩ`. Integrating this
scalar equation separately gives a **0.819463 V waveform peak** at y
and a **0.748083095 V fundamental**. Orders 7 and 15 give 0.748083239 V
and 0.748083095 V for the fundamental. Raise the order to check the
effect of omitted modes.

For `idt(u, initial)`, every nonzero mode obeys `jωz = u`. At DC this
requires **zero mean input**. Feedback must determine the integration
constant. The transient initial value provides a bias guess only.
For example, `B1 y 0 V={idt(1Meg*v(in,y),2)}` tracks the input mean
and has gain `1/(1+jω/1Meg)`. The open-loop `idt(v(in),0)` of case 18
has a free constant for a pure cosine and drifts for a biased cosine.
If replacing the integral DC equations restores a singular Jacobian's
rank, HB reports `E_ANALYSIS`. Use `.tran` to ask for a trajectory from
a specified initial state.

Run `python3 tools/test.py rf` to repeat the checks.

## Stored charge and strong drive

For a junction with transit time τ, a conduction current error at mode h
also appears multiplied by jω[h]τ in the charge term. Backtracking on the
largest raw residual can force tiny steps even when a voltage update
would help. On the damped retry, after the first step and with a fresh
Jacobian J, compare the size of J⁻¹r for the old and trial residuals.
Both solves use the same factors and the same state units. Convergence
still requires the physical residual and the state correction to pass,
followed by the doubled-grid test.

The initial prediction and the retry each allow 80 iterations. If the
first full step overflows or its scaled residual times machine epsilon
exceeds the larger of 1 and the initial residual norm, switch immediately
to damping and use both budgets together. This is a starting heuristic.
It cannot certify a unique or stable periodic orbit.

Yotta 22 at `7e7b02a` exhausted both attempts. Its 3 V, 10 MHz source
drives a junction with 50 ns transit time through 50 Ω and 200 nH.
The first full prediction gave a scaled residual above 10³⁶.
The requested order 15 now converges. The fifth harmonic is still
0.33% below the settled transient.

| Calculation | Fundamental peak (V) | Fifth peak (V) |
| --- | ---: | ---: |
| HB 15 | 0.276376994 | 0.175757924 |
| HB 31 | 0.276248373 | 0.175696520 |
| HB 63 | 0.276250175 | 0.176409498 |
| HB 127 | 0.276250103 | 0.176342728 |
| Transient 20 ps | 0.276250202 | 0.176344563 |
| Transient 5 ps | 0.276250211 | 0.176344570 |

For the transient, replace the tone by `sin(0 3 10Meg 0 0 90)`
and use `.tran 5p 1u` and `.four 10Meg v(out)`. The nearby 2.8 V
[check](check.py) also shifts the phase by 23° and reconstructs the
output from the source current and the two linear impedances.
Run `python3 tools/test.py rf` to repeat the checks.

## Can a small residual hide BJT truncation?

For one- and two-tone HB, Mirch checks the sampled mean-square
nonlinear conduction current at each BJT terminal that can move. It compares this
with the sum of retained squared Fourier coefficients, counting both signs
and DC. If the RMS exceeds 1 pA and the omitted power exceeds half the
retained power, HB reports `E_HB_ORDER`. This flags large omitted currents
even after the quadrature converges. A stalled Newton solve still returns
`E_HB_NEWTON` and can report a fraction for the last iterate.

This is a heuristic. A low impedance may suppress the voltage response
even when the omitted current is large. A resonance can do the opposite.
The check sums nonlinear conduction at a node and excludes displacement
current. It exempts ideal independent voltage paths to ground. The
[bipolar_order test](check.py) replaces a 1 Ω base drive with an ammeter,
checks both full and reduced equations and compares the collector
fundamental to a scalar exponential load line at 1,024 phases.
Run `python3 tools/test.py rf`.

At `9b484b9` the Yocto 22 Class-F PA returned 1.58733, 1.84354 and
1.64387 V peak at orders 11, 21 and 31. Those solutions retain only
29.89%, 44.42% and 54.71% of the mean-square base current. Order 15
stalls. Raising the order to 127, 159 and 193 gives 1.664595, 1.664673
and 1.664683 V. The supplied transient gave 1.670352 V. Extending it to
30 µs with `tran.method=bdf`, `rtol=1e-6 atol=1e-9 maxsteps=3000000`
and maximum steps of 100 and 50 ps gives 1.66467536 and 1.66467513 V.
These calculations share the same BJT model.

### Two-tone BJT and diode truncation

Two-tone HB applies the same test to diode conduction. For a plain diode
it checks the node sum. For a model with a private junction voltage it
adds the branch current back to the junction KCL row, in phase and in
the spectrum. The branch current alone has no omitted harmonics by
construction. An ideal imposed diode voltage exempts a zero-resistance
junction. With series resistance its internal voltage can still move.

The Yocto V8 [BJT mixer](bjt_mixer.cir) and [peak detector](peak.cir)
gave the following 5 MHz peak voltages at `9cc8025`. The first three
rows now return `E_HB_ORDER`. The sampled fraction includes DC.

| Circuit and orders | HB peak | Retained conduction power | Settled transient peak |
| --- | ---: | ---: | ---: |
| V8-06 BJT (3,1) | 18.9033 mV | 17.57% at base | 86.9990 mV |
| V8-23 diode (1,1) | 813.8604 mV | 7.91% at junction | 610.6447 mV |
| V8-23 diode (3,1) | 790.4168 mV | 24.91% at junction | 610.6447 mV |
| BJT (13,5) | 91.3819 mV | 72.46% at base | 86.9990 mV |
| Diode (13,5) | 612.0345 mV | 93.45% at junction | 610.6447 mV |
| BJT (5,13) | 86.6722 mV | 96.56% at base | 86.9990 mV |
| Diode (7,7) | 610.6949 mV | 95.39% at junction | 610.6447 mV |

Passing still leaves a 5% BJT error at (13,5). Refine both axes,
especially the stronger LO. Replay the last two rows with

```sh
sed -e 's/harmonics=3/harmonics=5/' -e 's/harmonics2=1/harmonics2=13/' tests/rf/bjt_mixer.cir | out/mirch -
sed -e 's/harmonics=1/harmonics=7/' -e 's/harmonics2=1/harmonics2=7/' tests/rf/peak.cir | out/mirch -
```

For the transient replace each `tone(0 A F 0)` with `sin(0 A F 0 0 90)`.
Replace HB and measurements with `.tran 1p 800n` and `.four 5Meg 21 v(c)`
(use `v(out)` for the detector). Halving the step from 2 ps moved both
peaks by less than 5 nV. Independent ngspice-47 runs with `.tran 1p 1u
790n 1p`, `.options reltol=1e-6 abstol=1e-12 vntol=1e-9 nfreqs=22
fourgridsize=10000` and `.four 5Meg v(c)` or `v(out)` gave 86.999 and
610.645 mV. The [regression](check.py) also checks a weak BJT drive and
integrates an imposed diode current by factoring the Shockley exponential
into independent phase integrals.

## Would a 10 nA third harmonic limit pass?

The [transistor](triode.cir) **conducts throughout the cycle**. Its drain
voltage briefly dips below the 200 mV overdrive, taking it out of saturation.
At 16 and 32 evenly spaced phases, both grids missed the dip and predicted
a zero spur. The third harmonic is **11.967 nA peak**, over the limit.

The missing current in amperes is
`max(0, 0.4 cos(θ) − 0.399)² / 2`, where θ includes the drain phase.
The [check](regions.py) integrates that expression on its positive arc
and checks complex phase, source/drain reversal, both polarities and a
second tone on the gate. The [cutoff](cutoff.cir) example has that same
pulse as its entire current.

For one Fourier axis, Mirch splits the phase integral at zeros of Vgs−Vto
and Vgd−Vto for level-1 devices with constant threshold. With channel
length modulation it also checks Vds. [The search](../../src/rf/panels.hpp)
uses the retained Fourier coefficients to bound curvature and locate
crossings between samples. The solver recomputes the boundaries as the
voltage changes, applies a 12-point Gauss rule on smooth panels and
checks a finer subdivision. It keeps the FFT if there are no cuts.
Roundoff limits the resolution of nearly tangential contacts. Excessive
subdivision reports `E_HB_ALIAS` or `E_HB_SIZE`.

For two axes Mirch starts with an FFT and checks the sign of each surface
separately. If all samples are on one side but a curvature bound allows
a crossing, it refines. A second hidden excursion on a surface already
crossed elsewhere can still escape that check. The FFT checks linear
voltage differences, including intrinsic BSIM4 Vds and the joins of
the level-1 body law. It can miss a narrow excursion of the shifted
threshold before switching to panels.

**An accurate integral can still give the wrong decision.** With a 5 Ω
drain load in [the same test](regions.py), order 3 gives a 6.133 mA spur,
below a 7 mA limit. The order check now rejects it after observing
7.324 mA at order 5. Order 32 gives 7.4664 mA, within 31 nA of a direct
quadratic load-line solution at 32,768 phases. The difference comes from
omitted voltage harmonics. Raising only the quadrature density misses it.

## A switching mixer with two difficult phase integrals

When both FFT axes still need refinement at 64 or more phases each,
Mirch can split the harder axis at MOS region boundaries. A shunt diode
can share that grid. BSIM4 with tunneling stays on the gate-current
path described below. At every phase of the outer
FFT, its inverse transform gives all the inner Fourier coefficients.
The one-axis crossing search and Gauss rule then apply to this row.
Keep the signed mode frequencies in the original tone order, even when
the second tone has the larger integration error. The independent check
bisects each Gauss panel and doubles the FFT length. An explicit
`samples` request keeps the uniform two-axis grid. The same sample and
storage limits apply.

For each candidate source, level-1 cutoff and saturation require the
signed gate overdrive relative to one end to equal the body shift.
Squaring the reverse-bias equation gives a trigonometric polynomial
of twice the voltage order. The forward tangent and clip are linear.
BSIM4 uses the **intrinsic** drain and source for reversal cuts.
On a constant-threshold level-1 arc the highest harmonic of a projected
stamp is at most four times the retained order. A 20-point Gauss rule
can span 3.7 cycles of that harmonic. Shorter arcs and the independent
halves use 6 to 14 points. Each rule has a mean error bound below
6e-17 per unit sinusoid in exact arithmetic. Other models rely on the
finer-grid check.

At `9cc8025`, Yocto V8-22 exhausted the phase budget on the body-effect
mixer at (7,2) and the differential pair at (11,2). The [RK4 checks](regions.py)
now put the body-effect IF within 111 µV of 20.40414 + j16.63163 mV,
and within 6 µV at (13,3). The differential IF is 57.70891 mV against
57.70966 mV by RK4. Giving both switches body effect yields 57.37671 mV
against 57.37812 mV. The phase limit remains 1,048,576 samples per
evaluation.

Run `python3 tests/rf/gate_mixer.py out/mirch-models` for Yocto V8-07.
At (3,1) the reversing switch gives 5.147402 mV at 50 MHz. At (3,3)
it gives 5.178537 mV. With the same BSIM4 model, ngspice 47 gives
5.178535 and 5.178542 mV. Replace both tones with cosines, use
`interp reltol=1e-7 abstol=1e-15 vntol=1e-10` and project the last
20 ns of a 40 ns transient with output and maximum steps of 0.5 and
0.25 ps. Accurate phase integration alone cannot repair low RF order.

At `9b484b9`, Yocto 24 exhausted the sample budget at orders (1,1).
Integrating at switching boundaries resolves that projection, but it
predicts just **10.343 mV** at the 1 MHz IF. Only 38.19% of the
mean-square channel current survives. Mirch now applies the same
[order check](#can-a-small-residual-hide-bjt-truncation) to free
level-1 MOS terminals in two-tone circuits and reports `E_HB_ORDER`
at (1,1). The check follows the channel even with a different model
elsewhere in the circuit. The regression adds an isolated diode with
series resistance and capacitance before and after port reduction. The weak-LO control at (1,1) still returns 2.47179 mV.
At full LO the IF reaches 23.82383 mV at (7,2), 23.97326 mV at (13,3)
and 23.98125 mV at (17,3). Changing both drives to cosines in a 3 µs
BDF transient gives 23.985319 mV over the last beat period at both
20 and 10 ps maximum step, with `rtol=1e-6 atol=1e-9`.

Run `python3 tools/test.py rf` for an independent [mixer check](regions.py).
It drives the switch directly, allowing a scalar time-domain equation.
Classical RK4 with 16,384 steps per beat gives 20.52319 + j16.78816 mV
at 10 MHz. The (13,3) HB result is within 7 µV. Reversing the axes
moves it by less than 1 pV. Neither agreement bounds the error of
other harmonics or rules out a missed crossing between outer phases.

## Can a resolved current pulse still give the wrong gain?

In one-tone BSIM4 circuits with gate current enabled, Mirch checks
the midpoint of a phase interval against the secant. A loaded gate
keeps the conservative current test at 2% of local peak with a 1 pA
floor. For prescribed gate voltages the test also looks at the current
slope with respect to phase. It obtains this from the device Jacobian
and the harmonic derivative of the terminal voltages. A 12.5% current
bend or a 20% slope bend triggers a split. A sharp slope change can
otherwise force repeated doubling of the whole grid. The Gauss rule
uses six points per panel on the initial mesh when there are current
cuts, the gates are prescribed and no sample count was requested.
Loaded gates keep twelve points. The independent refinement bisects
even the narrowest adaptive panel and always uses twelve points per
half. A pulse between all probes can still escape.

On both Gauss panels and one- or two-axis FFT grids, Mirch compares
mean-square nonlinear conduction current at a gate node against its
retained Fourier power, including DC. If the RMS exceeds 1 pA and over
half the power is missing, it reports `E_HB_ORDER` when a terminal can
respond to that current. The check uses the combined nonlinear row at
the intrinsic gate, including private gate nodes with `rgatemod`.
A 0 V sensor in series with a drive resistor leaves that impedance in
place. Mirch traces independent voltage sources to ground before
eliminating passive nodes. A gate clamped by an ideal source is exempt
only when the intrinsic return terminals are also clamped. The test
needs an observable gate row and is a heuristic for severe truncation,
with no error bound.

The [Quecto differential pair](../quecto/README.md) shows why checking
a stiff gate matters. The gate voltages are prescribed, but the drains
and common source can move. At order 15 only 2.69% of the mean-square
gate current survives. The drain fundamental of the truncated solution
was 0.500 V versus 1.594 V on a settled transient. Raising the order to
63 captured just 8.25%. A 10 mV drive on the same devices passes the
order check and agrees with the transient within 1 nV.

The [clamped pair control](../quecto/replay.py) measures a nonzero
gate current even with all four terminal voltages prescribed.
Its fundamental should be the negative of the Fourier integral of
gate conduction plus jω times the gate-charge coefficient. Reproduce
the [adaptive Simpson integral](gate_clamp.c) directly from BSIM4.

```sh
cc tests/rf/gate_clamp.c out/bsim4.a -lm -o out/clamp
out/clamp
python3 tests/quecto/replay.py out/mirch-models --case 8
```

At order 15 the 20,965-sample result agrees with the direct integral
(−95.302087 − j107.324345 µA peak) to 11 fA. Setting `samples=64`
keeps the same starting grid density but uses the full rule throughout
and takes 28,453 samples. The original unclamped deck still refuses
the truncated result. A local CLI replay took 104 ms versus 171 ms
at `e0ede08`. Applying the short rule to loaded gates caused Quetta
10 to stall before its order check, so those retain the full rule.

Two amplifier examples from the Exa gauntlet at base `fb42859` illustrate
the difference. With a 1.109 V peak drive into the BJT amplifier (16),
the first grid needed 46 Newton iterations. At order 11 the output
fundamental and third harmonic were 3.25264 V and 1.05854 V peak.
Order 31 gave 3.25397 V and 1.06673 V, close to 3.25403 V and 1.06674 V
from `.tran 5p 160n` and `.four 100Meg v(out)`.

The BSIM4 amplifier (Exa 32, Yotta 06) has a 50 Ω gate resistor and
`igcmod=1`. With a 150 mV drive the earlier DC start at `7e7b02a`
produced 79.5702 mV at order 31 before the current check rejected it.
A settled transient gives **230.921 mV**. A concentrated drain spectrum
on the transient trajectory cannot rule out a narrow gate-current pulse
on a different HB trajectory.

For a loaded gate, [the initial guess](../../src/rf/gate_seed.hpp) now
uses two SDIRK2 cycles at the faster fundamental. The first drive on
each axis defines a zero crossing for startup. For two tones, sweep
the slower phase through `2Hslow+1` equally spaced offsets. At every
instant the slow phases form a uniform grid. Over the second cycle
the fast phase covers one turn. Projecting the states with the actual
frequencies and phase offsets gives an estimate of each signed mode
without waiting for a beat. The transient uses `rtol=1e-3` and
`atol=1e-6` only for this estimate. HB then solves at the requested
settings and checks grid refinement and omitted current as usual.

The warmup has a shared budget of 32,768 accepted steps, counted in
`stats.steps`. Lines, MIX sources and systems above 2,048 unknowns skip
it. A failed warmup can fall back to the DC start. Neither approach
guarantees a unique or stable branch. A single warmup cycle can be too
short, particularly on lightly damped circuits.

Reproduce with `python3 tests/exa/replay.py out/mirch-models --case 32`.
With `.tran 0.5p 8n` and `.four 1G 100 v(d) v(g)` the drain and gate
fundamentals are 230.92072 and 120.12194 mV. Order 31 gives 230.92109
and 120.12190 mV. Order 63 gives 230.92069 and 120.12194 mV. Order 5
still reports `E_HB_ORDER`, including with a 0 V ammeter, 1 nH inductor
or `rgatemod=1`.

For two 50 mV tones at 1 and 1.01 GHz (Yotta 07), the DC start stalled.
Check the 1 GHz fundamental and 990 MHz intermodulation against bins
100 and 99 of `.four 10Meg 101 v(d) v(g)` after `.tran 2p 110n`.

| Method | Drain at 1 GHz | Drain at 990 MHz | Gate at 1 GHz |
|---|---:|---:|---:|
| 5 × 5 | 3.03461 mV | 10.39537 mV | 48.05935 mV |
| 9 × 9 | 3.07347 mV | 10.33620 mV | 48.06406 mV |
| Transient | 3.07384 mV | 10.33505 mV | 48.06411 mV |

The 5 × 5 basis still misses the fundamental by 1.3% despite passing
the grid and current checks. Increase both orders for a tighter result.

### Does a concentrated transient spectrum justify a small voltage basis?

The [Quetta](../quetta/README.md) amplifier (10) and mixer (09) expose a different
limit at `e749ae1`. For the amplifier, DC through order 9 carry 99.25%
of the mean-square **source** current on the settled transient. This
includes displacement current. The order-11 HB iterate that passed the
grid test had a 28.69 mV output fundamental. The transient gives 68.99 mV.
The order check correctly refused that iterate. On its own trajectory,
the retained modes include just 0.261% of the sampled mean-square **gate
conduction** current, whose RMS is 22.57 µA.

Mirch now reports this fraction and RMS at the gate with the largest
omitted fraction. If Newton stalls, it can give the same information
about the stalled iterate, including at ideal voltage drives. This does
not change acceptance. At order 31 the amplifier still stalls with
0.616% retained. In the mixer at orders (5,2) the stalled iterate
retained 3.73% at an LO gate. These last two estimates use unconverged
states and quadrature grids.

Reproduce the voltage truncation experiment with NumPy, a C compiler and
the same BSIM4 archive used by the executable.

```sh
python3 tests/rf/gate_projection.py out/mirch-models --report
```

The [check](gate_projection.py) interpolates the final cycle of a
40 ns mixer transient or 8 ns amplifier transient. A separate [C
probe](gate_probe.c) evaluates the same device law before and after
discarding voltage modes outside the requested basis. At 50 MHz the
difference of the two mixer drain currents, including jωQ, should cancel
(1/(200 Ω) + jω·2 pF) times the differential voltage. At 1 GHz the
amplifier gate currents should cancel the current into the 50 Ω resistor.

| Circuit | External current, peak | KCL error, full trace | KCL error, projected voltages |
|---|---:|---:|---:|
| Mixer | 1.739 mA | 0.133 µA | 2.480 mA |
| Amplifier | 0.509 mA | 0.013 µA | 0.684 mA |

These are 0.05 ps quadrature results. At 0.1 ps the projected errors
were 2.481 and 0.684 mA. The check requires less than 1 µA imbalance
on the full trace and more than 100 µA after projection. This checks
the transient branch independently of the HB solver. It cannot exclude
other roots. In particular, two ngspice 47 Gear transients with 0.2 and
0.1 ps maximum steps gave very different mixer IF amplitudes (51 mV and
2.00 V). To repeat, replace the four TONE sources with cosine-phase
SIN sources as in the check. Use `.option method=gear maxord=2 interp
reltol=1e-5 abstol=1e-12 vntol=1e-8`, run `.tran STEP 40n 20n STEP`,
and project `v(op,on)` at 50 MHz over the last 20 ns. Treat the Mirch
transient's 345 mV as branch-specific.

A control keeps gate current enabled and sets `pigcd=1` on each model,
changing BSIM4's partition of gate current. Mixer IF at orders (5,2)
and (9,3) is 50.278 and 50.308 mV, against 50.307 mV in transient.
The amplifier gives 28.743 mV at orders 11 and 31 and in transient.
This model edit isolates the sensitivity. Mirch never applies it
automatically. Warm starts with extra samples and continuation in
the initial KCL residual also stalled on the original models.

### Can a gate resistor hide a missing current pulse?

The [two-tone LNA and mixer check](gate_mixer.py) enables gate current
on the [Quecto 04 network](../quecto/README.md) without the body
resistors. At 350 mV LO amplitude, three independent probes of Newton
solutions on successively finer grids each lose more than 90% of
the sampled mean-square gate current at the same LO terminal. Mirch
now stops with `E_HB_ORDER` in this case. The diagnostic distinguishes
the unresolved quadrature from a final spectrum. This is a conservative
heuristic. More samples could change the branch or the power estimate.

At `rgatemod=3` the intrinsic gate row includes a large series current.
On the 256 × 128 probe it retains 99.42% of 92.06 µA RMS by power.
Summing the external, midgate and intrinsic conduction rows cancels the
series current. Only 0.513% of the resulting 4.584 µA RMS survives by
power. Two-tone HB also applies the existing final order check to this
sum at terminals used only by BSIM4 gates with tunneling enabled. The
sum reuses the transformed KCL rows. Shared drains, other nonlinear
terminals and mixed direct and private gate connections keep the
individual row checks.

Run `python3 tests/rf/gate_mixer.py out/mirch-models`. At `e0ede08`
the original direct-gate case exceeded 90 s and the distributed gate
stalled in Newton. The new refusals took 1.1 and 2.1 s respectively.
No IF value is reported for either. Reducing only the LO drive to
100 mV gives 992.168 and 76.754 µV peak at IFp. The two sides have
opposite signs and advancing the LO by 90° rotates the signed
(−1, 1) phasor by −90°. A transient check gives 992.185 and 76.741 µV
with 1 ps and 2 ps maximum steps. Replace the cosine-phase TONE drives
by SIN with 90° added to each phase and use `.tran 1p 150n` followed
by `.four 10meg 5 v(ifp) v(ifn)`. The transient shares the model and
still shows a small difference between the two sides.

## Does a local spur cancel at the supply?

Two saturated transistors each draw a 25 µA peak second harmonic.
Each drain connects to the supply through a 50 Ω resistor and a
[lossless line](../line/README.md). The 2.5 ns difference in flight
times is half a period at 200 MHz.

```sh
out/mirch tests/rf/cancellation.cir
out/mirch tests/rf/cancellation.cir T2.td=3.35n
```

The [nominal lines](cancellation.cir) cancel the second harmonic at
`Vdd` to below 1 fA. A 100 ps delay edit raises it to **3.140 µA**,
over a 1 µA limit. Both runs give 1.25 mV at the right drain. The
matched source absorbs every return, so each supply current is the
delayed square-law drain current. The [independent check](lines.py)
adds the phasors analytically. It also splits one line into thirty
sections and checks the reduced solve.

Use a four-terminal T card with differential ports. Mirch adds two
port current unknowns per line at each retained frequency. At DC the
voltages agree and currents into the two ports sum to zero. At a signed
frequency f, each incoming wave `V − Z I` equals the other port's
outgoing `V + Z I` times `exp(−j 2π f td)`. Splitting the cycle count
into high and low parts before reducing its phase preserves fractional
turns on long flights for the parsed binary64 inputs.

An ideal voltage drive on an open quarter-wave line has no finite
steady solution. At exactly 1 Hz and 0.25 s the AC and HB solvers now
report `E_SINGULAR`. Previously AC used a nonzero floating-point
cosine at π/2 and returned 1.63 × 10¹⁶ V for a 1 V drive. With 250 MHz
and 1 ns, decimal conversion introduces a tiny detuning. For line
phases within four machine epsilons in radians of a quadrant, Mirch
also tests for singularity at the quadrant and can report `E_LINE_POLE`.
Harmonic balance checks the loaded Jacobian after convergence, or the
last Jacobian if Newton stalls after damping. In the latter case the
diagnostic describes a singular linearization at that bias. A nonlinear
load can still support a solution elsewhere. The [line checks](lines.py)
compare an open line with a diode on an unrelated node against a line
loaded by opposing diodes using a separate Fourier projection.

The answer otherwise uses the original phase. In a reduced nonlinear
solve the check applies to the passive interior and directly retained
line stamps. It can miss a pole that depends on several interacting
delays. Check loss, detuning and waveform stability separately.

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
For P > 0, clamp the 1 mA unit to the interval [P, 1000 P]. Before
roundoff, this keeps the doubled-grid KCL tolerance at most
0.8 × rtol × P even for weak currents. A branch correction uses the larger of 1 mA and that branch's
largest coefficient. The line search keeps the units fixed while comparing
steps. A spur far below the largest mode on the same terminal can still
require tighter tolerances.

The private [behavioral state](#behavioral-sources) equations have
their own units. A rate correction uses the larger of 1 and its largest
coefficient magnitude. An integral residual uses the larger of 0.001
and the largest integrand coefficient magnitude. Moving a large gain
inside the integral can otherwise make roundoff alone exceed the target.

At a balanced output even the largest coefficient can be cancellation
noise. For each external node, average the sum of absolute stamped
currents less the absolute net current over phase. Allow up to 64
binary64 epsilons times this local cancellation in the Newton residual
if the ordinary tolerance is smaller. Cap the extra scale at the
cancellation itself. The state correction test stays in force.

Yotta 08 at `7e7b02a` stalled at iteration 5. The two ideal controlled
voltage sources fix opposite LO voltages, isolating the RF and output
arms of the diode ring. At zero output the two output diodes have
identical voltages and currents. Both requested products now measure
zero. The [reduced check](check.py) moves the pair and load together
by 1 nV at 105 MHz. The output tracks that signal with 51 µA peak
flowing in each diode at 100 MHz. Adding a 100 Ω link from the RF
node to the output in the original ring produced 0.436607 µV at
5 MHz and 6.777876 µV at 205 MHz, matching a 400 ns transient with
a 10 ps step and `.four 5Meg 41 v(d)` within 1 pV.

The regression integrates the square-law current over its conducting arc
and checks DC and all four complex harmonics. At `kp=89` the DC result
is −0.38897833303 A and the fundamental magnitude is 0.71849242884 A.
Scaling the transconductance parameter and the load conductance together
leaves the 0.143698486 V drain fundamental unchanged. The
refinement budget allows 12 grids, subject to the memory limits below.

**Limits.** This is a driven finite Fourier projection. Stability,
subharmonics, autonomous oscillation and noise require separate analysis.
Coincident or unresolved frequencies within the retained rectangle are
rejected. High-order aliases from outside that rectangle can remain in
commensurate-tone problems. Cascade elements still require AC analysis.
At most 16,383 signed modes and two million real coefficients are allowed.
Port reduction is preferred above 2,048 real coefficients. The
nonlinear coupled system is limited to 2,304 real coefficients after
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

## Short conduction pulses

[Time the cutoff example](panels.py) on the public launch tree
(`5691704`) and with phase subdivision. Use a previous executable
built with the same flags as the candidate.

```sh
python3 tests/rf/panels.py path/to/previous/mirch out/mirch --repeat 7
python3 tests/rf/panels.py path/to/previous/mirch out/mirch --rss
```

Medians in milliseconds on shared Linux x86-64, Makefile defaults,
seven alternating trials per setting, warm filesystem. Timing includes
deck generation, a fresh process per input, JSON parsing and scoring.
Every result met 10 fA absolute error on DC and third harmonic magnitude
at `rtol=1e-7`. Peak child RSS from separate GNU time trials was
9,324 KiB before and 6,656 KiB after.

| Script | Previous ms (range) | Subdivision ms (range) | Nonlinear samples, before → after |
|---|---:|---:|---:|
| Cutoff | 20.23 (19.28–21.56) | 1.60 (1.14–1.84) | 98,240 → 892 |
| Seven gate phases | 117.79 (113.11–118.97) | 9.38 (8.47–9.95) | 589,632 → 6,196 |
| 100 Ω and 200 pF drain network | 20.01 (19.27–22.45) | 1.39 (1.27–1.73) | 98,240 → 892 |
| Always saturated | 1.50 (1.08–1.61) | 1.32 (1.03–1.68) | 96 → 96 |

The loaded reference filters the current by the parallel RC transfer.
The smooth case has no resolved speed difference. Panel projection costs
more per point than the uniform FFT, particularly at high harmonic orders.
These measurements apply to the small one-axis examples.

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

Add `--line` to the same command to drive the drain through 50 Ω and
a 173 ps, 50 Ω line. The matched driver presents 50 Ω to the transistor
at all frequencies. Its supply current arrives one flight late. The
check compares all 112 components with the transient, then compares
one line and seventeen cascaded sections against a local 50 Ω resistor
with the predicted phase shift applied to drain current alone.

On the line variants the initial ngspice refinement from 0.5 to 0.25 ps
moved the CMG second harmonic by up to **1.81 budgets**. The script
records that shift and refines once more to 0.125 ps, keeping the
original 2 pA plus 20 ppm limit. The last refinement used at most
45.2% of a budget. The worst HB difference from that reference was
15.1%, and increasing HB order from 5 to 9 changed a result by at
most 7.0%. The largest error against the local resistor plus phase
shift was 5.63 × 10⁻¹⁹ A. This last comparison checks line handling
within one engine and shares the transistor evaluation.

## Test both third-order products in a loaded LNA

[The two-tone check](../../bench/noise/intermod.py) drives the
[2.4 GHz receiver](../../bench/noise/lna.cir) at 2.4 and 2.5 GHz through
its 50 Ω source resistance. Each generator contributes 20 or 40 mV
open-circuit peak. Compare the weaker carrier to the larger of the
2.3 and 2.6 GHz products. Require 30 dB separation. This directly tests
a finite-drive spur limit and assumes no extrapolation to an intercept.

```sh
python3 bench/noise/intermod.py --mirch out/mirch
python3 bench/noise/intermod.py --mirch out/mirch --ngspice out/references/bin/ngspice-47
```

At `e989348`, order (5,5) gave **38.587 dB** at 20 mV and **28.819 dB**
at 40 mV. The ngspice 47 transient predicted the same pass and failure.
The script checks peak voltage at all four frequencies to 0.1% relative
for orders (4,4) and (5,5). The reference projects one coherent 10 ns
window from 320 ns with 0.5 ps interpolation and step cap. The second
command repeats that calculation and a 1 ps version starting at 230 ns.
Their largest difference was 0.03% relative. Both engines use the
same BJT card. This tests the predicted spectrum on that model.

Startup matters. At 40 mV, moving the 1 ps window to 30–40 ns
(`transient(exe, .04, 30, 1)`) raised the upper product from 4.91 mV to
8.45 mV. A single input bias time constant of 3.3 kΩ × 8 pF is already
26.4 ns, although the signal period is less than half a nanosecond.
