# Does a bipolar ramp heat the resistor continuously?

A 1 kΩ load swings between −1 V and +1 V relative to a 3 V return in
[one microsecond](driver.cir). The source endpoints both dissipate
1 mW in the load. Joining the power samples gives 1 nJ. Instead, for
normalized time u the load absorbs (2u−1)² mW. The exact work is
**333.333 pJ** and the instantaneous minimum is zero halfway through.

```sh
python3 tools/test.py -j2 cli/power
out/mirch run tests/power/driver.cir
out/mirch run tests/power/driver.cir tran.method=bdf
```

SDIRK2, BDF and trapezoidal integration
all measured 333.333 pJ into the resistor, −333.333 pJ into the source,
447.214 µW RMS and zero power at 500 ns. The meter integrates products
of the interpolated terminal variables. Unknown curvature in those
variables still requires time-grid refinement.

[The check](check.py) also integrates the exponential diode law
independently, compares a BJT with series contact resistances against
its external supplies, and reverses the direction of capacitor energy
transfer. For C(V) = C₀(1+aV+bV²), the stored work from zero is
C₀(V²/2 + aV³/3 + bV⁴/4). The test clips the voltage ramp and checks
both signs, the average power and the voltage source work.

## Work at a fixed supply

The [check](check.py) puts a −2 V source between a 5 V reference and a
3 V rail. The load draws 3 pC while a buffer returns 1 pC. The source
absorbs 4 pJ. At `d643c49`, SDIRK2 could integrate the current but
reported `unresolved_jump` for the work. It now multiplies the complete
interval's stage current mean by the fixed voltage at each unresolved
corner. A clipped unresolved interval still withholds its result.

BDF and trap use the same conduction integral and terminal charge
difference as the corresponding current measurement. With BSIM4 enabled,
the check switches an inverter. Requesting only work on its 1 V supply
formerly hit the time resolution limit. Work and charge now both take
2,343 BDF steps and give −19.276 fJ and −19.276 fC.

## Work at a diode with stored charge

For junction conduction J and charge Q the terminal current is
`J + dQ/dt`. Trap can alternate between two current estimates even
when the charge is smooth. At `d643c49` a power average on one
rectifier in a switched bridge made trap stall at 29.84 µs. BDF and
trap now check the conduction predictor separately for integrated
diode current and work. For work between a and b, use the **external**
voltage V, including the series contact. Integration by parts gives

```
∫ V i dt = ∫ V J dt + V(b) [Q(b) − Q(a)] − ∫ [Q − Q(a)] dV
```

Six Gauss points integrate the product of the voltage and conduction
polynomials exactly. The same points sample the nonlinear charge law
on the interpolated junction voltage. Refine the grid to test this
last quadrature and the underlying trajectory.

Run `python3 tests/power/check.py out/mirch`. A 0 to −1 V ramp on
`C(v) = 1 pF / sqrt(1 − v)` stores 390.524 fJ and the return releases
it. A linear 1 pF junction behind 100 Ω absorbs 490.005 fJ during the
1 ns ramp. A 550 mV forward ramp with 3 ns of transit time transfers
2.74344 pJ. Both methods match these predictions within 1 ppm.

## What does a transistor in cutoff absorb?

The [gate ramp](gate.cir) stays below threshold. With a 700 mV drain
bias and the source and body at ground, the 100 mV midpoint gives a
gate contribution of +2.8 µW and a drain contribution of −14 µW.
The device returns **11.2 µW**. Drain power alone overstates this by
25%. The net stored energy change is −1.12 fJ from ½CΔ(V²) for each
of Cgs and Cgd. The test checks both sources, the device and the
unchanged count of four MNA unknowns.

## How long is a programmable load over its rating?

In the [load ramp](overload.cir), a 1 V supply has 1 Ω output resistance.
Over 1 µs the load current rises linearly from 0 to 1 A. At a fraction
u of the ramp, the voltage at the load is 1−u V. The absorbed power
u(1−u) W starts and ends at zero. A 187.5 mW limit is exceeded **from
250 ns to 750 ns**, including a peak of 250 mW. The supply delivers
500 nJ, of which the wire dissipates 333⅓ nJ and the load 166⅔ nJ.

```sh
out/mirch run tests/power/overload.cir
python3 tests/power/ratings.py out/mirch --show
```

The default solve can take a single step. The meter splits the terminal
product at its stationary point, counts arrivals on each monotone piece
and checks both pieces before declaring a suffix safe. FIND and DERIV
use the contact fraction in the original step. To see why this matters,
run `out/mirch run tests/power/overload.cir --ask 'touch p(Iload) rise=1 level=.25'`.
An exact tangent in one solve can land a fraction of a femtowatt below
the limit in another. Both report `uncertain_crossing`. A resistor or
ordinary diode reversing polarity has a known zero at the turn, so the
meter can still identify that touch.

The optional [rating sweep](ratings.py) varies supply, reference offset,
resistance, limit and integration method. On x86-64 and ARM64 Linux,
all 243 runs agreed with the predictions. The largest timing error was
1.82 × 10⁻¹⁸ s. The largest energy error divided by supply voltage
squared times duration over resistance was 1.02 × 10⁻¹⁴. These are
affine terminal trajectories. For a curved waveform, vary the step cap
and tolerances to check whether the samples resolve every excursion.

## How much energy crosses a 2 pF isolation capacitor?

[Two local supplies](floating.cir) sit at +400 V and −400 V. The gate
ramps 600 mV in 1 ns. An ideal capacitor transfers 1.2 pC. Its current
is 1.2 mA during the ramp and its stored energy rises by
1.2 pC × 800.3 V = **960.36 pJ**. Each 400 V source supplies 480 pJ.
The same current charges a capacitor between two grounded signals with
the same slope, but its work would be just 0.36 pJ.

```sh
out/mirch run tests/power/floating.cir
python3 tests/power/check.py out/mirch
```

When a MOS circuit or a floating waveform connects to ground through
one fixed voltage source, the general transient solver can use its local
reference for bias and integration. For example, a 50 µV sine on a 400 V
rail used to stall Newton on the first step. Differentiating even a
single lost voltage bit through 10 pF can dominate the current error
as the step shrinks. The [check](check.py) predicts the current from
dQ/dV times the local slew, then adds a 1 pF stray to physical ground.
Only the stray draws current from the rail.

Resistances, inductances, independent sources and known MOS models
preserve all terminal differences. A fixed capacitor between
two such domains has an extra constant charge. Its **derivative** is
unchanged. The power meter restores the physical voltage before
multiplying by the current. The check follows both ammeter polarities,
all-node and selected traces, and edits to both references in one stream.
At 400 V the 10 fV calibration cannot be recovered by subtracting two
rounded absolute trace columns. Measure the difference directly.

Disconnect the coupling capacitor and there is no external path for
current through either reference. Summing the component's KCL equations
cancels every internal current. Mirch can ground the local return and
keep its zero-valued reference source as a separate, unloaded branch.
Connecting a capacitor to a different domain blocks that reduction.
Changing capacitance also requires both terminals to stay in the same
reference frame. Unsupported devices, explicit initial conditions,
prebias and nodesets keep the original coordinates.
