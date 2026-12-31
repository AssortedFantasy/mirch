# A designer arrives with an unfamiliar example

Can a caller-owned script answer the electrical question? These exercises start
from the ngspice examples, use fresh native descriptions, then check the
result against circuit equations. No script from the examples runs. A
successful check of a blocked case means that the simulator declined the
model. The designer still lacks the answer.

Run from the repository root after building Mirch. The first two commands
need only Python 3.10+ and the binary. Omit `--show` for silent checks.
The last two use the example decks in the [ngspice source cache](../../docs/references.md).
Point both at another examples directory if you already have the source.

```sh
python3 bench/first_use/workflows.py --show --details out/questions.json
python3 bench/first_use/workflows.py --only bandwidth --show
python3 bench/first_use/workflows.py --examples out/model-sources/ngspice/examples
python3 bench/first_use/survey.py out/model-sources/ngspice/examples --details out/inventory.json
```

`--examples` adds a hash check of the original files. [The list](profiles.sha256)
was fixed before the independent migration prototype was tested. These are
now public regression cases. The new circuits in [workflows.py](workflows.py)
encode electrical choices manually. No compatibility or automatic conversion
rate follows from the results. The selected questions emphasize cases with a
closed form and include a hard counterexample to that selection bias.

## Decisions and evidence

Each row names a `--only` selector. The detailed report includes the samples
used for each answer. Every numeric check also requires finite values,
matching case IDs, successful solve and measurement statuses and matching units.

| Selector | Question | Observed answer | Work required |
| --- | --- | --- | --- |
| sweep | What happens over ten top resistors and eleven source settings? | 110 divider voltages agree with the DC ratio to 1 pV | Bind both overrides from Python and collect each operating point. |
| startup | Does a charged or uncharged capacitor set the startup delay? | The uncharged 1 ms RC reaches half supply at 693.147 µs | Specify the initial state. Check the voltage and signed supply current at 101 times. |
| plot | Where is the bandpass maximum? | 160 Hz on the 50-point plot, 159.155 Hz analytically | Sweep single AC points and turn the complex ratio into dB. |
| sense | Does branch voltage divided by branch current return 1 kΩ with a parallel capacitor? | Yes at all 16 frequencies within 0.1 µΩ | Place a zero-volt ammeter in the resistor branch alone. |
| bandwidth | Does the passband exceed 500 kHz? | Yes, 1,458,679.148 Hz. Linear interpolation overstates it by 11,631.224 Hz. | Define the threshold on magnitude and refine both brackets. |
| phase | What does a pulse starting at +45° mean? | Three readings of the input convention disagree by as much as 2 V | Choose the prehistory explicitly. Bound the sine stimulus error. |
| noise | Does the bypass improve input-referred noise? | Output drops from 2.87888 µV to 63.72068 nV RMS. Input stays at 5.75776 µV RMS. | Combine resistance noise sources and integrate spectra in Python. |
| amplifier | Can 15 mA bias trim deliver 100 W into 8 Ω below 0.1% THD with the stated phase margin? | Blocked at the VDMOS model | Preserve the thermal ports, power devices, detailed bipolar models and feedback loop in a future end-to-end run. |

### When plot data can reverse a decision

For the second bandpass, the chosen crossing is **0.1 V magnitude** for
1 V excitation. An unspecified complex vector leaves room for other
interpretations. The original 10-points-per-decade grid supplies two brackets.
The script halves each 36 times, re-solving at the new frequencies.
For this circuit the independent transfer is
`H(s) = 5e-7 s / (1 + 2e-6 s + 5e-13 s²)`.
Its two positive-frequency magnitude crossings agree within 10 µHz.
A hypothetical 1.465 MHz minimum would pass on interpolated results and
fail on the actual circuit. The original 100 kHz and 500 kHz decisions
are more forgiving. This exercise omits the example's window statistics
and does not generalize the two-bracket search to arbitrary responses.

### Initial state is part of the stimulus

The phase example's title suggests a running periodic waveform. At 1 kHz
a 45° advance corresponds to 125 µs, so the pulse already starts high.
In the pinned source tree `src/spicelib/devices/vsrc/vsrcload.c` instead
uses the optional field as a cycle count by default. The first ramp then
starts at zero. XSPICE compatibility wraps the positive phase into a delay,
so the first ramp starts at 875 µs. The script tests all three conventions
over 2 ms. For the sinusoid, 1,024 linear segments per period give a
continuous interpolation error bound of `(2π/1024)² / 8 = 4.707 µV`
rounded up. The maximum sampled discrepancy was 4.463 µV. The bound
applies to the input and its ideal resistive load only.

### When an entire set of noise sources costs one drive

The electrical model is two independent 10 kΩ resistors at 300.15 K,
a 1 µF optional shunt and an ideal noiseless gain of five. Each resistor's
one-sided Norton density squared is `4 k T / R`. Separate AC injections
supply the complex transfer magnitudes, and the caller adds output powers.
Divide by the squared signal gain to refer the spectrum to the input.
Integrate in log frequency over 1 Hz to 100 kHz with 500 Simpson panels,
retaining each original 10-per-decade point. The test requires agreement
within 0.1 ppm RMS against the closed-form integral of
`4 k T R_eq / (1 + (2π f R_eq C)²)`, where `R_eq = 5 kΩ`.

The script independently checks a shortcut for a passive isothermal tap.
With all signal sources suppressed, inject 1 A there. **One solve** gives
`S_v = 4 k T Re(Z_tap)` for any number of thermal resistors in a passive
RC network. Indeed, for the grounded admittance `Y = G + jωC`, the noisy
current covariance is `4 k T G`. Since `G = (Y + Y*)/2`, multiplying by
`Y⁻¹` and its adjoint yields the Hermitian part of the impedance matrix
times `4 k T`. Here `*` denotes the conjugate transpose. This assumes a
nonsingular reduced network and uniform temperature.

An active output exposes the limit. Injecting 1 A directly into the
ideal voltage amplifier finds **zero output impedance**. The output
still carries 25 times the tap's noise power. Applying the shortcut
blindly there would give a false zero. None of these checks validates
device flicker, shot or correlated transistor noise.

## What the inventory means

At ngspice commit `a80f6e3e95d51534905b1f23410a951802666656` the survey
found 531 files in 38 first-level groups under `examples/`, counting all
`.cir`, `.deck`, `.net`, `.sp` and `.spi` files case-insensitively.
The SHA-256 of sorted hash and relative path records is
`a9fb1ee1ed7b6275b63a23ee5dd9495a2381bcb4d8e0b1deeceab2acb64d765c`.

| Signal in a file | Files |
| --- | ---: |
| Transient request | 301 |
| DC sweep request | 105 |
| AC request | 35 |
| Noise request | 13 |
| Model declaration | 319 |
| Subcircuit declaration | 155 |
| Include | 141 |
| VDMOS model | 18 |

These overlapping counts scan first tokens in deck statements and named
analysis requests even inside inert control text. They skip titles and
full-line star comments. No include, branch or parameter expands. Some
files are fragments, duplicates, deliberate errors or tests of language
features. The sample underrepresents private designs and other dialects.
It provides discovery leads without estimating market prevalence or
counting parser failures as design failures.

For optional syntax diagnostics on a trusted checkout, add
`--check out/mirch` to the inventory command. It runs only
`--legacy --check` and may read includes. Skipping or rejecting control
text has no effect on any electrical result above.

## Check the native noise path against the independent AC script

```sh
python3 bench/first_use/noise.py --show
```

[This comparison](noise.py) calls `--noise` separately. It checks each
requested spectral point against the explicit AC injections, then examines
integration error. With the ideal amplifier in the design, sampled
trapezoidal integration gives filtered output RMS errors of +0.451% on
51 log points and +0.00451% on 501. The checks allow 1% and 0.01%,
respectively. Spectral accuracy alone does not guarantee band accuracy.

A further test connects a 100 nF capacitor between the midpoints of
two dividers. For a differential readout the independent resistor
contributions add, even if the signal cancels exactly. With four 10 kΩ
resistors the differential signal vanishes at every frequency. One
early solve at 1,234 Hz returned gain `2.79e-17` and a spurious finite
input noise density squared of `3.48e15 V²/Hz`. Inserting a unity buffer
also exposed a weakness in checking cancellation only at the drive pins.

The test requires output noise and withheld input-referred noise for all
51 frequencies with direct, buffered, series-inductor and current drives.
Changing one resistor to 20 kΩ restores the signal. Another circuit with
a genuine gain of `5e-21` must retain its input spectrum. Together they
check the difference between cancellation and attenuation. Comparing
the primal and adjoint signal gains, and estimating their first-order
sensitivity to roundoff, provides a diagnostic. It gives no rigorous
bound on arbitrary ill-conditioned circuits.

Even well-conditioned gains at **every sampled frequency** can miss a
zero between them. The [twin-T experiment and proof](notch.md) derive an
interval test from the endpoint signal and adjoint capacitor voltages.
It catches a divergent input-referred band integral hidden behind phase
steps of just 13.17°.

## The return wire moves

Run `python3 bench/first_use/returns.py --show` after building Mirch.
These are synthetic designs with closed-form predictions. All 47 cases use
the batch interface with snapshot reuse. The transient runs use automatic
selection, explicit BDF and explicit trapezoidal integration.

* A 650 mV ground bounce produces a scope edge at 1.076923 ns. The
  receiver sees its first edge at 3.123447 ns. The script checks both
  crossings against the ramp and RC response.
* A 1 mV sensor rides a 400 V switching node. A 1 kΩ and 1 nF filter
  returns to that node, while the layout adds stray capacitance to
  ground. Peak disturbance stays below 200 mV for 0.1 and 0.4 pF, and
  exceeds it for 0.6 and 1 pF. The script checks both ramps and the
  recovery at two tolerances. It also compares complex voltage and
  current with the circuit equations from 1 kHz to 1 GHz.
* After one complete bus pulse the signed charge through the bus supply
  must equal `-Cstray × (Vout(final) - Vout(initial))`. At 0.1 pF the
  two large pulses leave just −0.48554 fC. On `0d0c0a0`, trap returned
  **+2.04109 fC** and BDF returned −0.65949 fC. On `b793e7a` both
  agreed with the closed form within 10 ppm at default tolerances.
  This identity requires no additional conductive path to ground.

Here is the independent ngspice replay for that last case.

```sh
out/references/bin/ngspice-47 -n -b <<'EOF_SPICE'
Isolation injection
Vbus ref 0 pulse(0 400 20n 10n 10n 2u 5u)
Vsignal in ref 1m
Rfilter in out 1k
Cfilter out ref 1n
Cstray out 0 0.1p
.option method=gear reltol=1e-7
.tran 250p 4u
.meas tran terminal find v(out) at=4u
.meas tran net integ i(Vbus)
.end
EOF_SPICE
```

ngspice 47 gave 5.85540 mV at 4 µs, consistent with the prediction.
Its current integral gave −0.746395 fC, compared with −0.741300 fC
at a 1 ns print step. Integrating a sampled waveform across sharp corners
can lose the small difference between two large pulses. Charge conservation
provides a separate check even when the terminal voltages agree.

### A 1 nV input on an 800 V bus

`python3 bench/first_use/returns.py --precision --show` adds 432 SDIRK2
solves. The input ramp spans one RC time constant. The amplifier gain
changes inversely with input amplitude, so its output magnitude at the
end of the ramp must always be 1/e V. Change polarity, bias, reference
trajectory and gain independently, then exchange the voltage amplifier
for a 1 mS transconductor and a load. These ideal readouts deliberately
ignore noise, input offset and bandwidth.

The old voltage-amplifier failure was visible at 100 nV on a steady
48 V supply. After compensating the state, six 1 nV transconductor runs
still failed on pulsed ±400 V and 800 V buses. A residual near 12.5 aA
on a 1 TΩ load shifts the next output by 12.5 µV. The iterated solver now
[checks that voltage error](../../docs/history/transient.md#floating-differential-amplifiers)
before accepting the step. Across this sweep the largest error at 2 and
3 µs was 37 µV on the normalized 1 V scale. Signed input charge agreed
with the RC solution within 184 ppm. These bounds apply to the specified
samples and circuits.
