# Is the unpowered rail safe after a second pulse?

A 3.3 V neighbour drives [this pad](pad.cir) through 1 kΩ. Suppose the
clamp must stay below 3 mA and the off rail below 0.30 V. These limits
and the pad are synthetic. Run both pulses with the same rail capacitor.

```sh
python3 tools/test.py -j2 current
out/mirch run tests/current/pad.cir
out/mirch tests/current/pad.cir tran.maxstep=5n tran.rtol=1e-7 tran.atol=1e-10
```

Before solving, the discharge time constant alone predicts that about
96% of the first rail rise survives the 90 µs gap. A 2.7 mA pulse for
10 µs can raise 100 nF by about 0.27 V. Expect a larger voltage risk
on the second pulse. The input also charges 100 pF at the pad, so the
supply and diode currents can peak at different times.

## What happened?

On base `cbc5735` plus the direct probes, the fine run measured a
**2.73494 mA** clamp peak and **3.14037 mA** delivered by the source.
Using supply current as a proxy would reject the clamp. The first rail
peak was 0.25960 V, with 0.24818 V left at the next pulse. The second
peak was **0.48309 V**. A single pulse would have missed the violation.

`i(Dclamp)` flows into the anode. Its integral over 115 µs was 49.70138 nC.
The [check](check.py) independently compares that charge to
`100 nF × final rail voltage + integral(i(Rbleed))`. It then inserts
a 0 V ammeter before the diode and repeats with reversed meter leads and
a heavier load.

| Discharge | Direct peak | Series meter at its peak magnitude | Direct charge minus storage and discharge |
| --- | ---: | ---: | ---: |
| 20 kΩ | 2.73494081 mA | +2.73493988 mA | −1.00 × 10⁻¹⁷ C |
| 5 kΩ | 2.73494085 mA | −2.73493992 mA | −7.29 × 10⁻¹⁸ C |

At the deck defaults the original four unknowns, all 5,385 accepted
steps and the complete state CSV matched a run omitting the three
device-current signals. The ammeter used six unknowns and 10,643 steps.
A direct question can still change which solver runs. It selects the
sampled path when a shortcut would otherwise use a reduced circuit.

The meter evaluates current at accepted states. In JSON,
`stats.extremum_at.peak` locates the winning
sample or clipped endpoint in seconds. `stats.sampling.peak` identifies
the contributing segment. On refinement the winning time shifted from
1.03560 µs to 1.03460 µs. The segment gives evidence for that run,
without bounding a continuous peak between samples.

## Can a parallel load move a diode trip?

A pad falls linearly from 550 mV to 0 V in 10 µs. Does the clamp
current fall below 1 µA in the first 500 ns? With an ideal drive,
even a 1 A load in parallel cannot change the answer. Try both loads
with `python3 tools/test.py -j2 current`. The [check](check.py) adds
clipped windows, reversed motion and an indexed bank of four clamps.

For IS = 1 fA, N = 1 and T = 300.15 K, put z = 0.55 V / (kT/q) and
h = 10 µs. The current is IS × expm1(z × (1 − t/h)). Inverting and
integrating it gives

- Trip at h × (1 − log1p(1 µA / IS) / z) = **254.441 ns**.
- Charge IS × h × (expm1(z)/z − 1) = **0.807838 pC**.
- Current at 5 µs of **41.4455 pA**.

At `e989348` the load hid the curvature in the total source current.
One accepted step described the voltage exactly. Joining the diode
**currents** with a straight line put the trip at 4.179 µs, outside
the deadline. It reported 8.589 pC and 859 nA at 5 µs.

The meter now uses the diode law on the straight **voltage** segment.
For normalized endpoint voltages u and v the mean is
IS × ((exp(v) − exp(u))/(v − u) − 1). The [implementation](../../src/meter.cpp)
scales from the larger endpoint for wide sweeps and uses a midpoint
expansion on short ones. Both the loaded one-step run and the 380-step
unloaded run matched the predictions above with unchanged time grids.

This assumes the voltage between accepted samples is linear. A 1 µA
to 1 mA **current** ramp through a lone diode curves the voltage.
Here the old interpolation had an advantage. KCL predicts 5.005 nC
over 10 µs and the revised result differs by 0.153 fC at default
tolerances. Refine the grid on curved signals. A current-only trace
cannot reconstruct the new interpolation in deep reverse bias, where
several distinct voltages round to the same current.

## Can a grounded amplifier read a floating sensor?

The [check](check.py) drives a diode on a 400 V rail at 100 mV plus
a 50 µV sine. The junction draws its Shockley current plus the slope
times 2 pF / √(1 − Vj / 1 V). The grounded voltage amplifier and a
transconductor driving 10 kΩ must both report **26.496 mV** at 15 ns.
Both sense ports draw zero current. Their input pairs can use a
[local reference](../power/README.md) independently of their outputs.
The diode's private Vj already measures a voltage difference.

## What is still missing?

The [ordinary diode](../diode/README.md) represents conduction only.
The experiment omits a regulator, avalanche, stored junction charge and
self-heating. The ammeter checks orientation and a different circuit
formulation using the same model. A separate closed-form check compares
a current-driven diode and capacitor at 750 ps and over the first 1.2 ns.
See [probe conventions and limits](../../docs/measure.md#physical-conventions)
before applying this to a different device or analysis.

## Capacitor current and charge

What does a 1 pF capacitor draw when a 1 V source charges it through
1 kΩ? The answer starts at 1 mA and falls to 1/e mA after 1 ns. At
`rtol=1e-6` on base `bd828ca` plus these probes, [the test](check.py)
gave **0.367879387 mA** at 1 ns. An independent run with ngspice 42
and its own capacitor current gave **0.3678794 mA**.

```sh
python3 tools/test.py -j2 current
ngspice -b tests/current/rc-reference.sp | grep -E '^(half|last) '
```

The point probe uses KCL. At an accepted state, collect the signed
static currents F at each node, including inductor and voltage-source
branch currents. The unknown slopes u satisfy

```text
C u + B δi = −F
Bᵀ u = source voltage slopes
```

C is the capacitance matrix, including fixed MOS gate capacitors. B
connects the independent voltage sources. Their current corrections δi
allow the source constraints to impose the instantaneous derivatives.
For a [buffered capacitor](../corner/README.md#buffered-capacitors), the
output also contributes a column to B. Its voltage constraint gets
the extra control derivative, with no current into the control port.
One arbitrary common slope per floating capacitor and source component
drops out of every terminal difference. The meter shares the corner
solver's matrix construction. Constant capacitances share one factorization.
With a voltage-dependent capacitor it evaluates dQ/dV at each accepted
bias before solving for slopes. This matters even if only a fixed
capacitor is measured. Across two parallel 1 pF capacitors at zero
bias, 1 mA initially divides into 0.5 mA per branch. Omitting a
voltage-dependent neighbor would assign the whole 1 mA to the fixed
one. The tests check series and parallel connections in both orientations.

A direct 0 V → 1 V → 0 V triangle with 1 ns ramps instead demands
+1 mA then −1 mA from a 1 pF capacitor. The test checks both limits
in CSV and keeps the original state trace byte for byte. A capacitive
divider tests the split between parallel branches and reversed pins.
A sinusoidal drive tests a changing derivative within a smooth segment.

For the integral, fixed C makes the charge transfer depend only on
the terminal voltages at the two window edges. The 1 ns RC result
was 0.632120613 pC. This route also works with a delayed line.
Asking to trace an integral names its instantaneous signal in amperes
and requires the [point probe laws](../../docs/measure.md#physical-conventions).
The accepted grid still sets the interpolation accuracy for window
edges and can miss peaks. Refine the steps before using a small margin.

The static current sum matters too. With a 100 aA
[sensor](../differential/sensor.cir) between two opposing 1 A sources,
the compensated endpoint balance gave 60.68341 aA at 0.5 s. The test
uses the exponential response to the 1 ms linear turn-on.

## Driving a current mirror from a capacitive load

A point probe can project a displacement current after a solve. What
happens when a controlled source needs that current *during* the solve?
Pipe this grounded example to the CLI and repeat with each method.

```sh
out/mirch - tran.method=bdf <<'DECK'
V1 x 0 sin(0 50u 20Meg 0 0 40)
C1 x 0 10p
F1 out 0 V1 1
R1 out 0 10k
.tran to=30n maxstep=1n maxsteps=20000 rtol=1e-6 atol=1e-12
.measure output v(out) at=15n
.end
DECK
```

KCL requires Vout = R₁ C₁ dVin/dt = **−0.532844 mV** at 15 ns. The
operating point has zero current, but the sine starts with nonzero
slope. At `625dc6e`, BDF and trap report `E_STEP` at 30 fs. SDIRK2
exhausts 20,000 steps after 0.162 ns.

For fixed linear RC networks the corner solve holds each capacitor
drop fixed. It solves simultaneously for relative voltage slopes,
common-mode shifts and branch current corrections. This lets an F
or H output respond to the displacement current, including through
a resistive feedback path. Differentiating the source voltage also
recovers the instantaneous current between corners. The original deck
now takes 70 BDF, 360 trap or 1,831 SDIRK2 steps. The tests check KCL
on all three methods, including a feedback resistor, a reversed sensor,
a buffered transimpedance output and the one-sided limits at a PWL
knot. The [sinusoidal constraint checks](../corner/README.md#sinusoidal-drive-through-a-controlled-source)
also cover a CCVS driving a capacitor directly when the sensed current
comes from a resistor. Sensing another displacement current can require
a second derivative.
