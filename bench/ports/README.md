# Will two equal signals cancel?

To test a transient channel fit, [change the receiver termination](recover.md).
The fastest falling edge misses the next rising deadline.

For a passive RC network, see [the contact stress test and eight-port
sweep](rc-mesh.md), including a transmission smaller than 10⁻³⁸.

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

## Can the same output drive a second receiver?

Three [attenuators](calibration.md) agree on complex forward transmission
and input reflection at every frequency. They give **151 or 167 mV** with
a second 75 Ω load. Two output noise readings with the first load in place
can decide a 160 mV limit for this family.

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

## Can a change of reference break a measurement?

```sh
python3 bench/ports/mesh.py --show
python3 bench/ports/mesh.py --bridges --case 3
python3 bench/ports/mesh.py --wide --show
```

The [mesh generator](mesh.py) builds 300 four-node resistor networks
with four to seven ports. Each gets a second trial with the port order
reversed and alternate terminal pairs swapped. To calculate the reference,
terminate each port with its own resistance and drive one at a time with
a 2 V source in series. Solve for the node voltages as rational numbers.
Subtract the 1 V incident wave on the driven port, then normalize each
outgoing voltage by the ratio of the square roots of the impedances.
Only this final conversion requires floating point. Check the new matrix
by permuting the original rows and columns and applying both polarity signs.

An early solver with outgoing wave refinement failed 40 of these 600
trials, even though all impedances were between 25 Ω and 100 Ω. Every
failure involved a network that could be separated at a single node.
Using that node as a local voltage reference resolved all 600 trials.
The two commands after the first deliberately challenge that build.

* `--wide` adds 1,500 meshes extending from 10⁻¹² to 10¹² Ω. With local
  references, 3,428 of 3,600 trials passed and 172 failed the residual check.
  At this stage the separate extreme contact sweep above also changed.
  It returned 3,153 passes, 155 residual failures and **four inaccurate
  monitor transmissions** at impedance ratios of 10³⁰.
* `--bridges` replaces the random examples with 1,024 bridge circuits.
  In case 3 the voltages of nodes 2, 3 and 4 agree exactly under excitation
  at port 1. Every current at node 4 vanishes. Removing any single node
  leaves a connected graph. Local references cannot separate this null.
  The full sweep gave 265 residual failures in 1,024 balanced trials.
  Increasing one resistance by just 1 µΩ resolved all 1,024 perturbed
  trials. Their smallest forward transmission was about 1.35 × 10⁻¹⁰,
  so this sweep tightens the absolute error limit to 2 × 10⁻¹³.

Use `--case` with the reported index to print the input and both port
lists. The default seed is 148250. Record the seed, Python version and
revision if you change the draw.

A follow-up checks reciprocity of normalized transmission in passive RC
networks. At an impedance ratio of 10³⁰, a tiny voltage error can matter
in one direction when it looks negligible in the other. The check allows
1e−8 relative discrepancy plus eight units of extended-precision roundoff
at one volt incident, applied to both voltage ratios. On the same
extended contact grid, 3,151 cases passed and 161 reported unresolved
residuals, including all four inaccurate cases above. All 396 ordinary
contacts and 600 ordinary meshes still passed. Reciprocal errors can
survive this check. A deep null may also produce an explicit failure.

### Proving a null without a cut vertex

In the failed bridge trial, node 4 and its neighbors form a set without
an incident drive. Ignore internal edges for a moment. Node 4 has no
outside connections. Nodes 2 and 3 have identical outside connections,
including resistor values. Tie the three voltages together. The merged
equation sets the sum of two identical currents to zero, so each vanishes.
All internal currents also vanish. This common voltage solves every
original equation. An undriven port counts as a resistor to its return.

After unsuccessful refinement, the [balance check](../../src/port_balance.hpp)
looks for this property in a passive RC network. It restores the equal
voltages and zero internal waves, then repeats the full residual check.
A difference of one representable step in an exterior resistance or
capacitance defeats the equality test. The method can miss other exact
nulls. Run `python3 bench/ports/mesh.py --bridges --show` to check all
2,048 trials. All passed with this correction, including the perturbed
circuits. With the nested reference fix the wide sweep passed 3,437 of
3,600 trials before and after the correction in a build without the
reciprocity check. Adding that check gave 3,343 passes and 257 explicit
residual failures on the wide sweep.

Equal divider ratios also work with unequal resistors. Replacing one
25 Ω + 25 Ω leg with 37.5 Ω + 37.5 Ω scales both exterior currents by
2/3. If the exterior current sums are positive multiples of one another,
each must vanish when their sum does. Mirch now checks this relation by
comparing exact ratios of the binary input values. Capacitor admittance
scales with capacitance, resistor admittance with inverse resistance.
Every exterior edge must have a corresponding edge of the same kind to
the same outside node. Splitting one resistor in two can defeat the test.

Run `python3 bench/ports/mesh.py --scaled --show` for ten divider scales,
monitor and polarity changes, and 1 µΩ imbalances. The equal-value check
failed 68 of 5,120 trials. The proportional check resolved all 5,120
under the same 2 × 10⁻¹³ absolute limit.

Linux AArch64 can supply binary128 as `long double` without a separate
`__float128` type. The mesh solver now uses this precision on retries.
The [scaled bridge regression](../../tests/ports/check.py) then
resolves the transmission null that previously gave `E_RESIDUAL`
with GCC on that target. The same build resolves the 10⁻¹⁸ reflection
from a matched 50 Ω load in series with 10⁻¹⁶ Ω.

For a controlled comparison, build with GCC 13.3 on Linux AArch64 and
run `python3 bench/ports/mesh.py --show` with each option below. The
control restores only `src/ac_wave_mesh.cpp` from `0d0c0a0`. Both builds
disable implicit contraction and include compensated row residuals.
Each trial compares against the rational reference above.

| Option | Trials | Control `E_RESIDUAL` | Passed with binary128 retry |
|---|---:|---:|---:|
| `--scaled` | 5,120 | 798 | 5,120 |
| `--wide` | 3,600 | 182 | 3,600 |
| `--bridges` | 2,048 | 635 | 2,048 |

Every control trial that returned an answer passed. These are small
passive meshes with a fixed seed. Larger graphs can still exceed the
elimination budgets, and this retry does not apply to active devices.
