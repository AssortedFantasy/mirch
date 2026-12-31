# One filter, five questions

[filter.mi](filter.mi) wires one low-pass filter. The `charge` experiment
starts at zero, `restore` starts at 100 mV and `settled` asks for DC. The
capacitor definition stays the same. A fourth experiment asks for the
1 MHz response. The fifth deliberately asks for a missing edge.

The time constant is 1 µs. In `charge`, half the supply is reached after
ln(2) µs. In `restore` the initial difference to the rail is 0.9 V, so
the crossing is earlier, at ln(1.8) µs. In `partial`, starting at DC
means the capacitor is already at 1 V. The final value is available
even though the requested second falling edge is absent.

## Preparing a trajectory

Every `tran` in this language trial declares its starting condition.
Choose `start=dc` for an operating point, `start=discharged` for zero
voltage across every explicit capacitor and zero current through every
inductor, or give each one a value.

```text
step = tran(stop=5us, start=state(dut.store.v=100mV))
```

The orientation is from the positive terminal to the negative terminal.
Set an inductor current with `coil.i=20mA`. By default `state` requires
a value for every capacitor and inductor, so adding a new cell cannot
silently change the starting assumptions. Use
`state(rest=discharged, bank[2].store.v=100mV)` when all other storage
should start at zero. The prototype supports one trajectory per
experiment. Internal charge in a compact model may require a DC start.

Optional controls are `maxstep` (time), `maxsteps` (positive integer),
`rtol` (dimensionless) and `atol` (voltage). The general integrator
uses a current tolerance in amperes equal to the voltage tolerance in
volts divided by 1000. These controls do not guarantee a particular
error on the reported crossing.

## Reading the result

```text
half = crossings(step.v(out), rising=500mV).first
third = nth(crossings(step.v(out), falling=500mV, from=1us), 3)
drop = at(step.v(src, out), 2us)
charge_in = integral(step.i(drive.p), from=0s, to=1us)
```

A voltage is relative to the second argument or to ground. A current
enters the positive terminal. `step.i(drive)` abbreviates `step.i(drive.p)`.
A source delivering current therefore measures negative. A reverse terminal
such as `drive.n` is rejected. In addition to solved branches, `op` and
`tran` support [direct measurements](../current/README.md) on R, fixed C,
I, G and ordinary diodes. See [capacitor limits](../../docs/measure.md#physical-conventions).

A threshold must have the signal's unit. Crossings, `min`, `max` and
`integral` accept a closed window bounded by `from` and `to`, defaulting
to the whole run. An ordinal starts at one within that window. A
missing crossing has no numeric value. An interpolated waveform can
miss events between samples, so absence alone is no proof of safety.

For DC, name the requested branch or voltage directly. For AC, use
`real`, `imag`, `mag` or `phase` on a named signal. Phase is in degrees.

Run the text reader, binder and analytical checks from the project root
with `make out/check-mi_experiment && out/check-mi_experiment`.
