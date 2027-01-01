# How far does a current clamp move with temperature?

The [example](clamp.mi) drives a diode in parallel with 1 pF at 1 mA.
A design limit of 800 mV passes at room temperature and fails at −40 °C.
This is a synthetic junction. A physical pad can have series resistance,
nonlinear charge, breakdown and self-heating. This test cannot establish
ESD survivability.

```sh
out/mirch run tests/diode/clamp.mi --experiment bias op.temperature=233.15K
out/mirch run tests/diode/clamp.mi --experiment response ac.temperature=398.15K
out/mirch run tests/diode/clamp.mi --experiment charge tran.temperature=398.15K
out/mirch sensitivity tests/diode/clamp.mi --experiment bias --wrt clamp.tnom
```

## Equation and range

Use the ordinary Shockley model for a junction held at a specified
temperature. The checked declaration and the positional card below describe
the same junction.

```text
clamp = D(pad, 0, is=10fA, ideality=1.2, eg=1.09V, xti=2.8, tnom=298.15K)
```

```text
D1 pad 0 junction
.model junction d (is=10f n=1.2 eg=1.09 xti=2.8 tnom=25)
```

Let T be the operating temperature, T₀ the reference temperature TNOM,
both in kelvin, and a = N kT/q. The law uses the default ngspice-47
level 1 saturation current temperature dependence (diotemp.c, TLEV=0).

```text
S(T) = IS (T/T₀)^(XTI/N) exp[EG (T/T₀ − 1) / a]
I(V) = S(T) expm1(V/a)
g(V) = S(T) exp(V/a) / a
```

The defaults are IS = 10 fA, N = 1, EG = 1.11 eV, XTI = 3 and TNOM =
27 °C. Checked EG specifies energy divided by elementary charge in volts.
IS and N must be positive, EG nonnegative and both temperatures above
absolute zero. XTI may have either sign. The JSON inspection fields
`is`, `tnom`, `is_at_temp` and `nvt` give nominal IS in A, TNOM in °C,
S(T) in A and a in V. If S(T) underflows to zero or overflows,
elaboration fails with `E_RANGE`. The operating temperature stays fixed
during differentiation. Use `--wrt` on a checked field or its supplying
parameter, including the reference temperature.

The law keeps the exact exponential in reverse bias. Ngspice uses a
continuation at strong reverse bias and adds a numerical shunt. The
comparison uses forward conduction. An explicit RTH selects the separate
self-heating model, where CJ0 retains its original constant-capacitance meaning.

## Process junctions

```spice
.model pad D level=3 is=1u jsw=1p n=1.2 rs=6e-10
+ cj=1m pb=.7 mj=.5 cjp=1n php=.55 mjsw=.3
D1 sense bulk pad area=6p pj=10u m=2
```

At level 3, each copy has 6 µm² of bottom and 10 µm of sidewall.
IS and JSW are densities in A/m² and A/m. The bottom capacitance
density CJ (CJO) and edge density CJP (CJSW) use independent
`PB/MJ/FC` and `PHP/MJSW/FCS` depletion integrals. At 27 °C the
example has 12 fF + 20 fF at zero bias and a 50 Ω series contact.
Use `mirch inspect` to check totals including the multiplier. A drawn
rectangle `w=2u l=3u` gives the same junction here. XW adds to both
dimensions before computing area and perimeter. Mirch applies M once,
including for rectangles. Use explicit AREA and PJ for cross-simulator
replay. A bare area or PERIM also works. AREA defaults to 1 and PJ to 0
unless supplied on the model. At level 1 these are dimensionless factors.
Instance `m` multiplies devices. Use `--wrt D1.mj` for the bottom grading
coefficient of a geometry-aware diode.

- Each emission law uses the temperature scaling above. Without NS, the
  edge uses 1 for its temperature exponent and N for its voltage slope.
  JTUN and JTUNSW add opposing exponentials with NTUN, XTITUN and KEG.
  IK (IKF), IKR and IKP soften the corresponding forward, reverse and
  sidewall currents by dividing by `1 + sqrt(|I|/Iknee)`. A zero knee
  disables that correction. Fitted laws use net-current shot noise.
  A zero perimeter removes all sidewall processes, including their noise.
  M copies contribute M independent flicker powers at current I/M each.
  The noise report lists local temperature overrides under
  `local_device_kelvin`.
- ISR adds a bottom recombination current before the knee correction.
  NR defaults to 2. With `u = max(Vj, −3 N kT/q)` and local
  temperature-adjusted VJ and MJ, the current per unit area is
  `ISR(T) expm1(u/(NR kT/q)) ((1−u/VJ)²+0.005)^(MJ/2)`.
  ISR uses the same thermal exponent as IS with NR in place of N.
  A twice continuously differentiable join within `10⁻⁶ N kT/q` of
  the reverse plateau prevents an artificial jump in the TT current.
  It moves u by at most `1.875 × 10⁻⁷ N kT/q`. AC and TT use the
  derivative of the whole product. A fit dominated by ISR near VJ
  can have negative incremental conductance. Check the fit range.
  The reverse knee IKR applies to any net reverse bottom current,
  including between the plateau and zero bias.
- TLEV 0 uses additive TCV. TLEV 1 and 2 use fractional TCV. With
  TLEV 2 the activation energy is E(T) = EG − GAP1 T² / (T + GAP2)
  with defaults 1.16 V, 7.02e−4 V/K and 1108 K. The current exponent
  uses E(T₀)/T₀ − E(T)/T, including for the separate edge and tunneling
  contributions. GAP1 and GAP2 are inactive at TLEV 0 or 1.
  TM1 and TM2 scale the bottom grading coefficient by
  1 + TM1 ΔT + TM2 ΔT², with ΔT measured from TNOM. The adjusted
  coefficient must remain between 0 and 0.95.
- Level 3 IBV gives the opposing breakdown current per m² at −BV, before knee
  correction. Ordinary leakage also flows there. A zero BV is rejected.
  TLEVC=1 replaces the silicon capacitance correction with linear CTA,
  CTP and potential shifts −TPB, −TPHP per degree from 27 °C.
  Set local temperature with TEMP (°C) or DTEMP (K above ambient).
- WM/LM and WP/LP add constant oxide plate capacitances at the junction.
  XM and XP are mask offsets in metres. XOM and XOI are in ångströms.
  Self-heating, a separate sidewall contact, and further temperature
  selectors are outside this model.

[Electrical checks](layout.py) compare area and perimeter derivatives,
reverse leakage, equilibrium noise and AC admittance with independent
equations. The ramp traverses both depletion joins and integrates
terminal charge under three methods. Its supply sees the opposite charge.

## Stored charge and breakdown

Adding any of the following fields selects the isothermal `junction_diode`
law. A checked instance can use
`D(pad, 0, bv=5.1V, ibv=1mA, rs=10Ohm, tt=2ns, cjo=20pF)`.
The device solves a local voltage **u** and terminal current **i**.

```text
V(p,n) = u + RS i
i = I(u) + dQ(u)/dt
Q(u) = integral from 0 to u of C(x) dx + TT I(u)
C(x) = CJO (1 - x/VJ)^(-M)                  for x <= FC VJ
```

Above the join, capacitance follows its tangent. The two terminal currents
are exactly opposite. AC uses the derivative of this same Q. The voltage
drop includes displacement current. Native CJO (also CJ0) is in farads,
VJ in volts, TT in seconds and RS in ohms. Defaults are zero except
VJ = 1, M = FC = 0.5. Both M and FC must lie in [0, 0.95].

BV adds an opposing exponential to the Shockley law. With
b = NBV kT/q the added term is proportional to
`exp(-(BV+u)/b) - exp(-BV/b)`. Its coefficient sets I(−BV) = −IBV,
including Shockley leakage, while I(0) stays zero. This level 1
normalization precedes additional recombination, tunneling, sidewall
and knee terms. IBV defaults to 1 mA and
must exceed the reverse leakage there. NBV defaults to N. This smooth
law differs from the piecewise ngspice reverse continuation. BV cards
use the net-current shot approximation and omit avalanche excess noise.
A nonzero RS adds an independent thermal voltage PSD of 4 kT RS.

Temperature adjusts CJO and VJ with the level 1 silicon junction law.
TRS (alias TRS1) and TRS2 multiply RS by 1 + TRS ΔT + TRS2 ΔT².
TTT1 and TTT2 do the same for TT. BV changes by −TCV ΔT, with ΔT
measured from TNOM in kelvin. All five coefficients default to zero.
The checked syntax uses `trs` and `cjo` for the aliased names.
Use DC or prebias to initialize storage. The model does not include
soft recovery, sidewalls, high injection or self-heating.

### What actually changed in the circuit?

The [electrical checks](dynamics.py) extend the original diode suite at
base revision `47fcc29`. Add `--ngspice` for the external comparisons.
Add `--buck` for three cycles of the existing [buck](../../examples/power/buck.cir)
with a synthetic catch diode. Replay the individual fixtures directly.

```sh
out/mirch bias tests/diode/zener.cir D1 --json
out/mirch tests/diode/recovery.cir
out/mirch sensitivity tests/diode/photodiode.cir --json
python3 tests/diode/check.py out/mirch --buck --ngspice out/references/bin/ngspice-47
```

- A 9 V supply and a 390 Ω ballast put the [5.1 V clamp](zener.cir)
  at 5.1786262 V at 27 °C. The test substitutes the solved current
  into the inverse junction law at −40, 27, 85 and 125 °C. At 125 °C
  Mirch gives 5.19763373 V and ngspice-47 gives 5.19805619 V.
  Reverse leakage there is appreciable. Ngspice iteratively matches
  an offset breakdown knee. Mirch enforces the specified current at
  precisely −BV. Neither law predicts avalanche multiplication noise.
- A 0.61 V ramp in 2 ns across a floating, zero-RS junction with
  ISR = 1 nA and TT = 30 ns crosses the reverse plateau. Integrating
  conduction independently and adding TT times the change in conduction
  gives 24.502917 fC. SDIRK2, trap and BDF agreed within 1 ppm at
  `rtol=1e-6`. A path of ideal voltage sources fixes the junction
  voltage slope, so displacement current remains observable even
  when the differential capacitance vanishes.
- The [recovery fixture](recovery.cir) reverses a 50 Ω drive from +1 V
  to −1 V in 500 ps. The current is already negative while the diode
  voltage is still positive. SDIRK2 and BDF both give a 30.3293 mA
  peak and 21.359 pC returned between 2.5 and 10 ns, within 0.001%
  of the independent ngspice supply-current integral. For TT alone,
  solving TT dJ/dt + J = drive for the conduction current J gives
  0.47430782 V at 3.5 ns. The check differentiates this closed form
  by complex step. Driving beyond charge exhaustion needs a real
  reverse path such as depletion charge or breakdown.
- The [photodiode TIA](photodiode.cir) has 100 V/V gain, 100 kΩ
  feedback, and 150 fF feedback capacitance. After finding the dark
  bias, the expected transfer follows by placing the junction admittance
  in series with RS. A 1 µA phasor gives −26.3651 + j43.2927 mV at
  10 MHz. The test also checks the AC derivative with respect to CJO.
- A driven ramp crosses FC, testing the integrated terminal current
  against the analytic charge change of 2.868370511 pC. For zero RS
  and positive CJO, a voltage source can impose the junction slope.
  In supported capacitive loops the solver uses the model's dQ/dV
  to recover instantaneous currents at the stages and slope changes.
  The raw step still satisfies the original charge equations. The
  [opposed pair](dynamics.py) tests both signs, diffusion charge,
  a moving common mode and an independent parallel capacitor.
- In [parallel_charge](dynamics.py) a zero-RS diode shares a node with
  a nonlinear capacitor. Transient sensitivities use raw SDIRK2 stages.
  For an unsensed diode the step controller checks conduction in amperes
  and displacement in coulombs. Eliminating the diode branch and applying
  fixed-step RK4 with a complex perturbation of the load predicts 344.167 mV
  and 890.853 µV/Ω at 100 ns.
- With M = 0, HB must reproduce
  a [separate capacitor](../rf/diode.cir) through the second harmonic.
  At equilibrium with N = 1 and BV absent, total short-circuit noise
  must equal 4 kT Re(Y), including both the junction and the contact.
- The converter reaches 0.668243 V (SDIRK2) and 0.668251 V (BDF)
  at 6 µs, with reverse peaks of 2.28571 A and 2.28532 A respectively.
  This is a startup consistency test. A fitted device and measured
  waveforms would be needed to infer hardware switching loss.

## Independent checks

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
make -sj3 out/mirch out/check-diode
out/check-diode
python3 tests/diode/check.py out/mirch --ngspice out/references/bin/ngspice-47 --report
```

The [CLI test](check.py) compares the two readers and a frozen library,
including an invalid cold edit and recovery. With bias current J and
B = J + S(T), the steady voltage is a log(B/S). The 3 GHz response
to 1 mA is 1 mA / (B/a + jωC). To check charging from zero volts,
substitute u = exp(−V/a) into C dV/dt = B − S exp(V/a). The linear
equation has solution u = (S + J exp(−Bt/(aC))) / B. Compare V at
750 ps and 1.2 ns. Complex-step derivatives of these closed forms
independently check all five card fields in DC and transient.

| Temperature | DC drop | At 750 ps |
|---:|---:|---:|
| −40 °C | 862.124 mV | 749.771 mV |
| 25 °C | 780.903 mV | 740.361 mV |
| 27 °C | 778.346 mV | 739.530 mV |
| 85 °C | 702.856 mV | 693.713 mV |
| 125 °C | 649.446 mV | 646.013 mV |

Across these five temperatures the largest difference from the closed
form was 1.08 nV with a 0.25 ps step ceiling. The largest difference
from ngspice-47 was 0.345 µV. Mirch uses the exact SI definitions of k
and q. Recomputing the formula with the older constants in ngspice-47
checks the size of that offset separately. Omit `--ngspice` to run only
the analytic checks. The [C++ test](check.cpp) also checks current and
conductance at reverse, tiny and forward biases in scalar and compiled
plans, including temperature updates and a partial SIMD vector.

## A weak DC return behind a series contact

At −40 °C with the default card, the zero-bias diode conductance is
about 1.028 × 10⁻¹⁸ S. Adding it to the conductance of a 209 mΩ contact
loses the entire contribution in binary64. Elimination can report a
singular pivot or produce a spurious one. Accepting an exactly zero
initial residual would miss a genuinely floating network.

For DC and transient Newton solves on R, V, L, C, I, K and ordinary or
self-heating diodes, [the solver](../../src/nodal_linear.cpp) groups nodes
connected through R, V and L. On groups without such a path to ground it
compares the response to a common shift with the sum of absolute
contributions. When cancellation threatens half the significand, use the
voltage at one node and differences from that voltage as unknowns. The
common column sums the individual device stamps before assembly. Opposite
contact contributions cancel and the weak return survives. A failed pivot
can also trigger a retry, including groups grounded by a weak resistor.
This retry remains available when another group already uses differences.
For example, a floating bridge input can require a common column while
the output capacitor hides the only path to ground on a short step.
If KCL within a group depends entirely on branch currents, its nodal
voltage block contains no entries to cancel. The screen leaves these
voltages alone to preserve small junction signals. The
[mixed return test](../nodal_linear/check.cpp) checks this screen and
two simultaneous weak returns with a second right hand side.
Both the transformed and original equations must pass the linear error
check. Thermal resistance sets a temperature reference only.

Run `python3 tests/diode/check.py out/mirch` for a 20-contact sparse path,
near-zero biases of both signs and an equal pair ramped to 650 mA in 1 µs.
Symmetry predicts 325 mA per branch and a 200 mA crossing at 615.385 ns.
A 10¹⁸ Ω contact between two separately grounded diodes tests the opposite
regime, where summing a common voltage and a nearly opposite difference
would obscure the small receiving voltage. A floating diode and a model
whose derivative has underflowed must still fail.

## Storage and reuse

A positional model and its instances share an immutable `DiodeCard`.
Consecutive checked junctions with equal fields can share the same card.
Editing one occurrence or scaling a parallel representative leaves the
original card intact. A default diode needs no heap allocation. Separate
inline cards with different fields can each require one allocation.

With GCC on x86-64 the shared pointer occupies the previous 16-byte IS/N
slot, keeping `sizeof(Device)` at 368 bytes in the base build. Inlining all
five fields cost 392 bytes even for a resistor. The packed plan stores
S(T) and a side by side, so repeated Newton evaluations need no extra
temperature exponentials or card lookups. Transient step limiting keeps
the two terminal indices and N in 16 bytes per diode.

### Floating returns in reverse bias

In `floating_returns`, the AC pair loses its numerical reference when
every diode current rounds to −IS. The two incoming and two outgoing
saturation currents cancel exactly. Mirch solves the resulting balance of
exponentials in log space, including the internal junction voltages of
series-resistance models. The full KCL checks still apply. This substitution
requires pairwise equal saturation currents. With a common transit time τ,
the net junction current J through the cut satisfies J + τ dJ/dt = 0.
The initial DC solution gives J = 0 for all time. Unequal transit times,
depletion charge, breakdown and external capacitive paths exclude this
reduction. The two-diode test gives a
3.2 V division of 8 V from the ratio of ideality factors alone.

A separate scalar calculation gives the bridge means. Let J(v) solve
`v = 1.05 VT log1p(J/IS) + RS J`. By symmetry the two AC terminals sum
to the output u. At each time solve the monotone equation
`w + 0.2 (J((w-u)/2) - J((-w-u)/2)) = |10 sin(120πt)|` for w by
bisection between zero and the drive magnitude. Then
`100 µF du/dt = J((w-u)/2) + J((-w-u)/2) - u/100 Ω`.
Starting at zero, RK4 at 5 and 2.5 µs with cubic Hermite integration of u
agrees within 1 nV on the final 20 ms mean. The regression allows 12 µV
on Mirch's adaptive grids and checks the terminal sum during blocking.

## Internal contact current

An SDIRK stage current includes a difference of charges divided by the
stage duration. Testing its pointwise interpolation can demand very small
steps even on a smooth sinusoid. With finite RS an internal junction
current also equals the contact drop divided by RS. For an unsampled,
unsensed contact SDIRK2 tests the drop on the junction voltage scale,
retaining the ordinary current allowance when larger. It still tests the
junction voltage and the stored charge increments independently.

The charge scale is the larger of relative charge tolerance and the
endpoint differential capacitance times the junction voltage tolerance.
For conduction alone the method checks either its ordinary current
budget or the difference between SDIRK and trapezoidal quadratures
against this charge scale. No Newton, KCL or device equation changes.
A probe of the terminal current retains the original sample test.

Run `python3 tests/diode/check.py out/mirch`. The 1 MHz divider in
`internal_contact` connects a 2 pF drive capacitor to a shunt load
and a 2 pF junction behind 1 Ω. Its second-cycle gain is
`sC / (sC + 1/R + sC/(1+sC RS))` to negligible leakage. At 1 kΩ
this predicts 3.76872051 mV peak. The 1 Ω and 1 kΩ loads took
362,514 and 57,774 steps at 7e7b02a. Both now finish under 15,000.
The linear divider checks phase and amplitude. It cannot establish
accuracy under reverse recovery. The [switch test](../switch/README.md#floating-plates-and-junction-contacts)
compares observed and internal diode currents during commutation.

### Zero junction charge during shooting

At zero series resistance the source can carry the full displacement
current. Near zero bias, relative tolerance on charge vanishes while
the absolute voltage tolerance still permits a change in charge of
`Cj(Vj) atol`. SDIRK2 propagates this allowance to unsampled diode and
driver currents in either orientation. The conduction and voltage tests
still apply. The raw stages remain available to the shooting Jacobian.

Run `python3 tests/pss/check.py out/mirch`. On `d643c49` the 1 MHz
rectifier in Zepto Z3-20 exhausted the clock at 330.62 ns. With
`rtol=1e-8` the mean is 4.208143214 V. Independently, let x be the
input, y the output and J the Shockley current at x−y. Integrate
`(10 nF + Cj) y' = J + Cj x' − y/(1 kΩ)` with RK4 from 4 V.
Using the third period, 200 ps and 50 ps grids agree within 5 pV
on the same mean. The regression uses `rtol=3e-8` and also checks
the mean source current against the resistive load.

### Stacked voltage supplies

A loaded midpoint between ideal voltage sources breaks the series
identity. For an unsampled tree of independent sources rooted at
ground, sum each child's KCL into its parent after adding the signed
junction charges. Internal source currents cancel. This changes only
the conduction and displacement tests. It leaves the stage equations
intact. Trees with a sensed or sampled source, other voltage branches
or a prior series reduction keep the previous tests.

In `stacked_supply` the upper source holds the diode return at 0 V.
The lower source also feeds a 10 kΩ midpoint load. The linear RC
transfer predicts −3.769315 mV at 1 µs. With either source orientation
the internal calculation used 2,020 steps, compared with 10,233 when
measuring both source currents. Those probes also check the 50 µA tap.

### A reverse current smaller than one binary64 quantum

Run `python3 tests/diode/check.py out/mirch`. The Yocto V8-10 reduction
ramps reverse bias by 2 mV from 18.6 V. The conductance is still positive,
but the resulting change in current rounds to zero. The total reverse
current remains 1 pA. The test checks its sign, the 1 µV across 1 MΩ
and the 100 pV across 100 Ω on all three integrators.

On `9cc8025` a second check after restoring the capacitor plate voltages
returned `E_BACKWARD`. Both coordinate systems now apply the same
[half-quantum bound](../linear/README.md) to the actual row coefficients.
The reported raw error can reach 1. Each audit counts affected rows,
so one equation can contribute in both coordinate systems.
The original three-phase bridge gives 163.60764 V mean load voltage on
SDIRK2 and 163.60665 V on BDF over the final 16.67 ms.
