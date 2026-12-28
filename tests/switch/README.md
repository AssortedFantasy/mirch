# Switching with feedback

Run `python3 tools/test.py cli/switch` or
`out/mirch run tests/switch/oscillator.cir --explain`.

The [oscillator](oscillator.cir) starts discharged. Its 1 V source and
1 kΩ resistor charge 10 nF while a 1 MΩ leak remains. Above 0.7 V the
switch shunts the capacitor through 500 Ω. Below 0.5 V it releases.
Each mode has an exact solution. For shunt resistance R the equilibrium
voltage is A = R/(R + 1000) volts, with time constant τ = A × 10 µs
using the numeric value of A. Traversing u to v takes
τ log((u − A)/(v − A)). No external waveform supplies a timing hint.

On the implementation based on `e989348`, the first close, first release
and fifth close measured 12.051018, 14.679199 and 43.029674 µs. The
calculation predicts 12.051038, 14.679229 and 43.029784 µs. The test
also compares the integrated switch and source currents with the change
in stored charge. Removing the initial state and asking for DC yields
`E_SWITCH`. Each resistance would demand the opposite state.

The ramp test deliberately allows a first step beyond two independent
deadbands. The earlier crossing forces a retry while the later gate must
remain off. The W slope case instead uses an imposed capacitor voltage.
Its sensor current jumps even though the capacitor voltage is continuous.

The locator sees the inner SDIRK stage and endpoint. A narrow excursion
between both samples can escape detection. Tighten the step limit and
repeat when a decision depends on a short pulse. No derivatives of
discrete event times are computed.

## Small-signal sign

The [reference circuit](vswitch.cir) holds 1 V across a smooth VSWITCH.
Raising its control voltage lowers the resistance, so the signed current
into the positive pin of Vd must decrease. The midpoint conductance is
100 µS. Differentiating the cubic interpolation in log resistance gives
a source current slope of −1.5 log(10⁸) × 100 µS = −2.763102 mA/V.

Run `ngspice -b tests/switch/vswitch.ng` from the checkout. With ngspice
47 in `ltpsa` mode the nine DC points followed the cubic. The DC currents
at 0.499999 V and 0.500001 V imply −2.763102 mA/V, but that build
reported **+2.763102 mA** for a 1 V AC control. The local test checks
the derivative against a DC finite difference, reverses the control
span and drives the channel and control simultaneously. Mirch agreed
with the negative DC slope for the original orientation. This comparison
only concerns the compatibility-mode VSWITCH card in this circuit.

## A pulse shorter than an accepted step

The first locator in `955c903` checked for a sign change at the inner
stage and endpoint. A 1 MHz, 1 V sine driving a 0.999999 V threshold
at `rtol=1e-4 atol=1e-6` produced no event. In fact the positive lobe
lasts acos(0.999999)/(π × 10⁶) s, about **450 ps**. The test also
subtracts a 2 MHz sine so neither source peak is the control peak.

Mirch now fits a quadratic through the start and the two stage values.
A suspected maximum within one stage defect of the threshold requests
a shorter solve. The fitted waveform never sets the latch. The 1 MHz
case closes at 249.774921 ns and opens at 250.225079 ns. Moving the
threshold to exactly 1 V gives no closure. This remains a sampling test.
An excursion invisible in the stage data, or an overdrive comparable
to rounding of the control difference, can still change the result.
