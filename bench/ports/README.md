# Will two equal signals cancel?

Connect two 100 Ω lines to a 50 Ω output at a tee. Drive both lines with
the same incident wave and terminate the output. At **500 MHz** the waves
arrive half a cycle apart. The output gets zero power. At **1 GHz** it
gets all the incident power. Every individual transmission magnitude is
unchanged between these experiments.

```sh
out/mirch ports bench/ports/tee.cir --port out,0,50 --port a,0,100 \
    --port b,0,100 --freq 500Meg --freq 1G
python3 bench/ports/check.py --show
```

The [tee](tee.cir) has a 1 ns difference in flight times. At the junction
let each arm have conductance Gᵢ = 1/Zᵢ. Voltage continuity and current
balance give Sᵢⱼ = 2√(GᵢGⱼ)/ΣG − δᵢⱼ. Multiply by exp(−jω(tᵢ + tⱼ)) for
the two trips. With waves normalized to their own reference impedances,
the fraction at the output is |S₁₂ + S₁₃|²/2. Add `flight=1505p` to the
command. Just 5 ps more delay on arm 3 changes the 500 MHz fraction to
**6.1684 × 10⁻⁵**, failing a 50 dB isolation requirement.

## Which way does the amplifier work?

In the [MOS stage](stage.cir) the ports are gate to ground (75 Ω), drain
to ground (50 Ω) and reference **to** monitor tap (100 Ω). Set the bias
before attaching any small-signal terminations. Loading the gate with 75 Ω
at DC would halve its 1 V bias and eliminate the gain.

```sh
out/mirch ports bench/ports/stage.cir drive=1.125 \
    --port g,0,75 --port d,0,50 --port ref,tap,100
```

This idealized MOS has no gate feedback. S₁₂ is zero. In saturation its
transconductance is 0.04 A/V² times the gate overdrive above 0.5 V. The
low-frequency drain load is 200 Ω in parallel with 50 Ω and with the
200 Ω monitor path. For a unit incident wave at the matched gate the
gate voltage is √75 V. Multiply by −gₘ times the drain load, then divide
by √50 to obtain S₂₁. At 1 Hz its magnitude rises from 0.81650 at 1 V
to **1.02062** at 1.125 V. Transposing this matrix reverses the conclusion.

## How small a contact can the monitor resolve?

The [contact](foil.cir) has resistance r between two terminals with
grounded reference impedances P and N. A third port measures across the
contact with impedance Z. Solve the two terminal balances with a bridge
conductance y = 1/r + 1/Z. The normalized determinant is D = 1 + (P + N)y.
Then S₃₁ = 2√(P/Z)/D, S₃₂ = −2√(N/Z)/D and S₁₁ = (1 + (N − P)y)/D.

```sh
python3 bench/ports/check.py --stress --show
python3 bench/ports/contacts.py --show
python3 bench/ports/check.py --ngspice out/references/bin/ngspice-47 --show
```

The [check](check.py) compares every complex entry to a closed form at
each frequency. Absolute error must be at most 2 × 10⁻⁹. Transmission to
or from the differential contact monitor must also agree to 2 ppm.
The optional [ngspice](../../docs/references.md) comparison uses its
native `.sp` analysis. Its port sources have DC paths, so their biases
match the calculated unloaded port voltages. The engines share the same
ideal circuit assumptions.

With the first Mirch build that refines the outgoing waves, all 162
nominal complex entries passed. Worst absolute errors were 2.2 × 10⁻¹⁵
or less for Mirch and 4.5 × 10⁻¹¹ or less for ngspice 47. Both runs used
the 1 mΩ contact. Adding `--stress` introduces four extreme contacts.
For r = 10 nΩ and 50 Ω references, S₁₁ should be about 10⁻¹⁰. Mirch
gave 10⁻¹⁰ and ngspice gave 2.085 × 10⁻⁷. The optional combined command
with both `--ngspice` and `--stress` failed all four ngspice cases.
At r = 10⁻¹⁶ Ω, Mirch's initial unrefined solve had lost the sign and
magnitude of S₁₁ despite a tiny backward error. Refinement recovered
10⁻¹⁸. The [focused regression](../../tests/ports/check.py) checks that
reflection with a tighter budget.

The [unequal-reference sweep](contacts.py) passed all 396 combinations
with impedances between 1 mΩ and 1 GΩ. Run it with `--extreme` to
reproduce the failures. Out of 3,312 cases, 3,117 passed, 155 failed
the residual check and 40 failed the backward error check. The smallest
ratio of largest to smallest impedance among failures was 10²⁴.
These synthetic cases probe arithmetic limits. They provide no bound
for arbitrary active networks or unmeasured frequencies.
