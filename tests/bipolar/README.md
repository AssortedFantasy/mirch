# Can a faster bipolar switch be trusted?

A design change removes 1 pF from a load but increases reverse transit time
by 147.8 ps. Which design discharges faster?

At 27 °C design B wins by 0.182 ps in this model. The ordering reverses
between 27 and 27.01 °C. Anyone who needs one winner over that interval
should treat the designs as unresolved. More accurate time integration
alone cannot settle that question.

This example uses synthetic cards and a deliberately close tradeoff. Run
the following from the project root.

```sh
make -s out/mirch out/check-bipolar
out/check-bipolar
python3 tests/bipolar/check.py out/mirch --report
```

## A benchmark with an exact answer for the change

Tie a transistor's collector and emitter to ground. Both junctions see
the same positive base voltage. Drive the base at 1 mA, then sink 50 µA.
Measure the time **between** two falling crossings after the ramp. The
history before the upper crossing drops out of this scalar problem.

The [generator](check.py) uses a 20 pF load and 1 ns reverse transit time
in design A, and 19 pF and 1.1478 ns in B. Both devices have a forward
transit time of 200 ps. The thresholds are 0.6575572335519461 V and
0.5800728669252809 V. These correspond to base currents of 200 and 10 µA
at 27 °C.

Set `NF=NR=1`, zero leakage, and let a = 1/BF + 1/BR. The junction
current J = IS × (exp(V/VT) − 1) gives base current I = aJ. Write P for
the constant pull-down current. Charge balance gives

```text
−(P + I) dt = C dV + (TF + TR) dJ
dV = VT dI / (I + a IS)
```

Integrating between the two thresholds gives an affine duration in C and
transit time. With H and L the base currents at the high and low thresholds,

```text
w = log((H + P)/(L + P))
α = (Vhigh − Vlow − VT w)/(P − a IS)
β = w/a
duration = α C + β (TF + TR)
```

At 27 °C the coefficients are 811.4424106 Ω and 5.48890906. This also
proves an exact difference for a pure TR change even with arbitrary shared
depletion and forward storage laws. The extra charge increments are common
to both integrals. The test repeats that comparison with Early effect,
high injection, modulated TF, nonlinear junction capacitances and two loads.

The SDIRK2 experiment on `f176fa6` gave these results.

| Setting | B minus A at 27 °C | Larger individual timing error |
| --- | ---: | ---: |
| Exact | −0.181652 ps | — |
| rtol=0.001, maxstep=2n | +1.348539 ps | 10.779589 ps |
| rtol=1e-5, maxstep=2n | −0.206674 ps | 0.047846 ps |
| rtol=1e-6, maxstep=1n | −0.180649 ps | 0.007681 ps |

The coarsest run passes a 20 ps budget for both measurements while
choosing the wrong design. The test preserves this example without
requiring a future solver to repeat the mistake.

With [automatic BDF for current drive](../../docs/transient.md#transient-steps-and-initial-state)
the same check gave −0.172474 ps and −0.181271 ps at the two tighter
settings. The larger individual timing errors were 0.440024 ps and
0.073927 ps, respectively. On `7e7b02a` SDIRK2 gave 0.152956 ps and
0.008429 ps. The default still resolves the ordering on this pair.
Use a refinement check for tighter timing budgets.

Now hold the **voltage** thresholds fixed and change temperature. The
model changes VT and IS, hence H and L. The exact difference crosses zero
near 27.0038161 °C. At 27.01 °C it is +0.294357 ps, compared with
+0.294152 ps in the refined simulation. The many digits locate a property
of the equations. No physical transistor calibration is implied. Even at
27 °C a 0.224 fF change in differential load can reverse this comparison.

## What the device supports

```text
Vcc supply 0 5
Rc supply out 2.2k
Vin input 0 0.65
Q1 out input 0 gain area=1
.model gain npn (is=7f bf=150 vaf=80 rb=25 cje=8p cjc=3p tf=350p tr=15n)
.op
.measure output v(out)
.measure rail i(Vcc)
```

Use `Qname collector base emitter [substrate] model [area=...]` with
`.model name npn (...)` or `pnp`. Substrate defaults to ground. A final positional
number can also specify area. Prefer `area=` when model names are
numeric. The model
is a level 1 modified Gummel–Poon subset. DC, AC and transient share the
same terminal currents, charges and derivatives. Use `init=op` or
[prebias](../prebias/README.md) when the device stores charge.

| Effect | Parameters |
| --- | --- |
| Transport, leakage and gain | IS, BF, BR, NF, NR, ISE, NE, ISC, NC |
| Early effect and high injection | VAF, VAR, IKF, IKR, NKF |
| Series resistances and base spreading | RC, RB, RE, RBM, IRB |
| Depletion charge | CJE, VJE, MJE, CJC, VJC, MJC, FC |
| Diffusion charge | TF, XTF, VTF, ITF, TR |
| Substrate | SUBS, ISS, NS, CJS, VJS, MJS |
| [Base flicker noise](../../bench/noise/README.md#semiconductor-sources) | KF, AF |
| Temperature | TNOM (alias TREF), EG, XTI, XTB, TLEV and deck `.temp` in °C |
| Linear junction temperature shifts | TLEVC=1, CTE, CTC, CTS, TVJE, TVJC, TVJS |
| First and second order coefficients | TBF, TBR, TNF, TNR, TNE, TNC, TNS, TVAF, TVAR, TIKF, TIKR, TRB, TRM, TIRB, TRE, TRC, TTF, TTR, TITF, TMJE, TMJC, TMJS with suffix `1` or `2` |

For ΔT in kelvin from TNOM, `tre1=.002 tre2=1e-6` multiplies RE by
`1 + .002 ΔT + 1e−6 ΔT²`. Use inverse kelvin and inverse kelvin squared in
`.mi`. Explicit TBF or TBR coefficients (even zero) replace the XTB law
for that gain only. The common leakage correction still uses XTB.
TLEV=0 uses the absolute temperature ratio raised to XTB, and TLEV=1
uses `1 + XTB ΔT`. TLEVC=0 applies the usual silicon junction correction.
TLEVC=1 scales each zero-bias capacitance by `1 + CT* ΔT` and subtracts
`TVJ* ΔT` from its junction potential. A temperature change always starts
from the original card, including the contact network.

[The card](../../src/bipolar.hpp) lists defaults. [Binding](../../src/bipolar_input.cpp)
creates contact branches at intrinsic terminals and applies
temperature corrections. Vertical substrate (`subs=1`) connects to the
internal collector and lateral (`subs=-1`) to the internal base. These
are the defaults for NPN and PNP respectively. A device area multiplier
scales all intrinsic currents and charges linearly and divides all three
series resistances. In particular, doubling area models two identical
parallel devices even in reverse operation. ngspice 47's default shared
IS path can scale the reverse saturation current twice for nonunit area.
The cross-simulator fixtures therefore use area one.

RB alone gives a fixed base resistance. With RBM below RB, the excess
resistance above RBM scales with inverse normalized base charge. Positive
IRB selects the distributed current-crowding law instead. Its argument is
the intrinsic base current per unit area divided by IRB. TRB, TRM and TIRB
adjust the three quantities independently. If both RBM and TRM are omitted,
the minimum tracks RB. Mirch rejects RBM above RB at the applied temperature.

The [contact](../../src/bipolar_base.cpp) senses both intrinsic junctions.
AC includes the resulting change in resistance with bias. Freezing resistance
at the DC point can give a different gain. Johnson noise uses the conductance
at fixed intrinsic bias and honors `--kelvin` and `--mute-noise 'r(Q1.b)'`.
[Terminal checks](spreading.py) compare the voltage, differential resistance,
thermal noise and small-signal gain derivatives against independent predictions.

A current source driving a cold base through a contact can have almost
zero initial junction conductance. After a failed start, the DC solver
estimates the forward voltage from the net injected current and translates
the free voltage-source tree. It preserves the imposed voltage differences.
Only the full device equations decide acceptance. At −40 °C the [quarter-area
test](spreading.py) with 1.25 mA base current predicts 1.097157969 V.

For extreme temperatures, the [storage tests](check.py) include a synthetic
range check from Zepto Z3-11. At −258 °C and TNOM=27 °C the IS multiplier
rounds to zero in binary64. With a nominal IS of 1e200 A the adjusted IS
still fits. The predicted collector current at VBE=1 V is 1.42767136e178 A.
Mirch combines the temperature shift with the nominal value in log space
when needed and rejects a positive parameter that scales to zero. This
checks arithmetic only. The model has no cryogenic calibration.

[The evaluator](../../src/bipolar.cpp) uses a continuous cubic reverse tail
below −3 emission voltages and the thermal constants of ngspice 47.
Excess phase, split external-base
capacitance, quasi-saturation extensions and breakdown
are unsupported. Unrecognized model options are errors. See the
[ngspice model description](https://ngspice.sourceforge.io/docs/ngspice-html-manual/manual.xhtml#magicparlabel-9009)
for background.

### Transit time at cutoff and saturation

For VBE ≤ 0 the TF charge is TF × IF, with IF the signed forward junction
current. Positive VBE also applies the inverse base charge and XTF correction.
At zero, charge is continuous but the two slopes can differ. AC uses the
nonpositive side at exactly zero, as does ngspice 42. A centered charge
difference across zero averages both slopes. In Zepto Z3-09 with IS=10 fA,
TF=1 µs, VAF=50 V, XTF=5, VTF=10 V and VC=5 V, the right slope is
1.1 × (1 + 5 exp(−5/14.4)) times the left. At 1 MHz a 1 V AC drive gives
−2.42923 pA imaginary base-source current at zero and −12.11352 pA at
+10 nV. [The device check](check.cpp) tests both one-sided slopes.

In deep saturation exp(VBC/(1.44 VTF)) can exceed binary64. Mirch rescales
the modulated charge and its derivatives without clipping the exponential.
Zepto Z3-10 with VBE=0.75 V, VBC=1.5 V, IS=10 fA, TF=100 ps, XTF=10 and
VTF=1 mV asks for about 9.62e441 C per unit area. This still fails with
`E_DEVICE`. [The range check](check.py) also holds the biases and VTF fixed
and reduces the prefactor. It verifies the AC current and its collector
bias derivative against the charge law.

## What a second simulator can check

```sh
python3 tests/bipolar/circuits.py out/mirch /path/to/ngspice-47 --report
```

The [amplifier](cases/amplifier.cir) tests both polarities at −40, 27 and
125 °C. Compare the DC operating point, complex gain and input current
from 1 Hz through 100 MHz. An independent centered DC perturbation checks
the low-frequency gain. The [switch](cases/switch.cir) checks the effect
of stored reverse charge. At TR=0 and 15 ns the turn-off delays were
38.914336 and 113.055871 ns. The 5 V rail delivered 6.7734 and 8.5952 nJ
respectively over 600 ns. Across both Mirch settings, turn-on and turn-off
crossings differed from the 25 ps maximum-step ngspice reference by at
most 0.075 ps. [The script](circuits.py) also checks reference refinement,
voltage, peak base extraction current and integrated rail charge.

The [device checks](check.cpp) independently test terminal conservation,
charge and current derivatives, polarity and area across 72 combinations
of bias, geometry, substrate orientation and temperature. None of these
checks validate a particular process or measured part.

## When the reference itself needs checking

Should doubling the emitter area give the same base current as putting
two unit devices in parallel? Reverse the usual active bias. Set both
base and emitter to 0.6 V, collector to zero, IS to 7 fA and BR to 4.
With no leakage the unit base current is IS × expm1(0.6 / VT) / BR.

| Engine | Unit base current | Two unit devices | One device, area 2 |
| --- | ---: | ---: | ---: |
| Mirch | 20.775935 µA | 41.551870 µA | 41.551870 µA |
| ngspice 47 | 20.775935 µA | 41.551870 µA | 83.103740 µA |
| Xyce 7.10.0 | 20.789554 µA | 41.579108 µA | 41.579108 µA |

All three agree with the unit-current equation using their respective
thermal constants. Xyce's slight offset follows from the k/q ratio in
`N_DEV_Const.h`. The ratio between area 2 and two copies cancels those
constants entirely. In the shared-IS path of ngspice 47's `bjttemp.c`,
the reverse saturation current inherits the area-scaled saturation
current and is then multiplied by junction area. The usual unit-area
test would miss this. Switching to forward bias restores the expected
ratio in all three engines.

The [replay](area.py) returns nonzero on any discrepancy, including
the one above. Omit the reference paths to check Mirch alone.

```sh
python3 tests/bipolar/area.py out/mirch --ngspice /path/to/ngspice-47 --xyce /path/to/Xyce-7.10.0
```

## A fast edge at a biased mirror

The [coupled mirror](cases/coupled.cir) replaces the two CMOS inverters
in Neon's pulsed Wilson mirror with a 5 fF coupling capacitor. The
[storage test](check.py) runs both polarities with BDF, trap and SDIRK2.
The rising drive supplies 1.8 V in 80 ps. Since the only path is through
the coupling capacitor, the signed source integral must equal
5 fF × (ΔVout − 1.8 V). For PNP the result is −8.99359 fC. Reversing
every drive and changing to NPN must reverse that sign.

At `f659a73` BDF and trap both failed Newton at the first ramp. Subtracting
two rounded transit charges can bury the increment and shrinking the step
amplifies that noise as a current. Bipolar networks with charge now use
the [checked tangent integral](../../docs/history/bdf.md#tight-compact-ramps)
on short or stalled steps. Both ramp endpoints reached 1.15147 V and
the rail recovered to 1.15019 V. For the first ramp, ngspice 47 Gear
also gave 1.15147 V at 27 °C with a 0.2 ps ceiling and `reltol=1e-5`.
At `reltol=1e-8` with tighter charge and voltage tolerances the reference
could stall at a corner.

For a 10 ps ramp the input can move much faster than the biased junctions.
BDF and trap now use the prepared Jacobian to identify columns where
every charge derivative is constant. Their displacement integrates exactly
even for a large drive step. The nonlinear motion screen still applies
to the junctions and the whole network must agree with sampled charge.
On `24e5d0e` the 10 ps PNP case with `maxsteps=120000` took 89,265 BDF
steps here. With the column check it took 529. Both gave 1.15150725 V
at the first peak. The test also replaces the 5 fF capacitor with two
fixed overlaps on a shorted level-1 MOS channel and checks the same
charge identity.
