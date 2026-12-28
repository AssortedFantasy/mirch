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

## What does a transistor in cutoff absorb?

The [gate ramp](gate.cir) stays below threshold. With a 700 mV drain
bias and the source and body at ground, the 100 mV midpoint gives a
gate contribution of +2.8 µW and a drain contribution of −14 µW.
The device returns **11.2 µW**. Drain power alone overstates this by
25%. The net stored energy change is −1.12 fJ from ½CΔ(V²) for each
of Cgs and Cgd. The test checks both sources, the device and the
unchanged count of four MNA unknowns.
