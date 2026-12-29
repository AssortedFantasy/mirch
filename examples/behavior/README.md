# Four transients and a small-signal check

Run each example with the core solver. The transient checker repeats the original
measurements with a fourfold smaller maximum step and extra probes. It
compares both runs to the equations below, so two identical wrong answers
can still fail.

```sh
out/mirch examples/behavior/battery.cir
out/mirch examples/behavior/pi.cir
out/mirch examples/behavior/chirp.cir
out/mirch examples/behavior/duals.cir
python3 examples/behavior/check.py out/mirch
```

## When does a battery alarm trip?

[The cell](battery.cir) starts with 80% of 3,600 C. The positive current
through the zero-volt sensor discharges it. A negative current returns
charge. `idt` gives the state of charge as a fraction, with 1 V on
`soc` representing 100%.

Under a 1 A load, the initial 3.98 V open circuit loses 75 mV in the
series resistance. After the first 100 ms ramp the lost charge is
`t − 0.05` coulombs with time in seconds. The 3.901 V alarm trips at
**24.05 s**. A 3.900 V alarm would stay quiet by just 8.33 µV. The
negative pulse returns part of the charge, leaving 18 C net discharge
and 79.5% remaining. Try `initial=.799` on the command line and see
how sensitive the timing is to that assumption. This simple cell has
linear open-circuit voltage and omits temperature and hysteresis.

## Will a PI loop meet both limits?

[The controller](pi.cir) drives a 1 kΩ, 10 nF plant with half the
instantaneous error plus its integral scaled by 100,000 per second.
The 1 V command ramps up in 2 µs. At 70 µs the command starts a second
2 µs ramp down to 250 mV.

With time in units of 10 µs, the output satisfies
`y″ + 1.5 y′ + y = 0.5 r′ + r` for command `r`. The
[checker](check.py) superposes the four changes of input slope using
the analytic ramp response. The peak is **1.034784 V** at about 41.16 µs,
within the 3.5% limit. At 130 µs the output is still only **241.17 mV**,
outside a ±5 mV settling band. These limits concern different parts of
one response. The driver has unlimited headroom.

## Will the twelfth edge arrive before 8.4 µs?

[The oscillator](chirp.cir) sweeps from 1 to 2 MHz. One volt on the
phase node represents one cycle. At time `t` in microseconds the
accumulated phase is `0.125 + t + t²/20`. Its sine crosses zero going
up at each integer phase. Cycle 12 starts at **8.371173 µs**. Simply
multiplying instantaneous frequency by time would double the quadratic
term and predict an early edge.

`ddt` differentiates phase to recover frequency. The meter should read
1.5 V halfway through the sweep. Probe away from discontinuities in
slope. Choose `maxstep` to resolve the fastest oscillation, even if
the phase voltage itself changes smoothly.

## Does the stored energy return?

[The two storage devices](duals.cir) follow the same dimensionless
curve `F(x) = 0.2 x + 0.8 tanh(x)`. For the capacitor, `x` is voltage
in volts and `F` gives charge in nC. For the inductor, `x` is current
in amperes and `F` gives flux linkage in µWb. Both differential slopes
drop with bias but remain positive.

The first pulses supply 1.5 nC and 1.5 µWb respectively. Inverting
`F(x) = 1.5` gives **3.507185 V** and **3.507185 A**. The second pulses
remove the same amounts. Both readings should return to zero by 4 µs.
The initial zero states are explicit through `init=given` because the
ideal parallel drives alone cannot establish a unique DC bias.

Work absorbed to the pulse peak is the integral of `x dF`, giving
`0.1 x² + 0.8 (x tanh(x) − log(cosh(x)))`. The sources therefore
measure **−1.778794 nJ** and **−1.778794 µJ** over the first 2 µs.
These are reversible storage laws. A hysteretic core could dissipate
energy over a full cycle even when its terminal current returns to zero.

## Do edits change the small-signal slopes?

[This AC deck](phasors.cir) biases the two storage devices at the same
numerical voltage and current. Both see unit AC excitation. At bias
`b` and residual slope `a`, the normalized differential storage is
`s = a + (1 − a)/cosh²(b)`. At 150 kHz the imaginary current entering
the voltage source is `−ω × 1 nF × s`. The imaginary winding voltage
is `ω × 1 µH × s`. A behavioral rate meter should independently recover
the second value scaled by `gain`.

The integrator removes the input bias before accumulating. Its AC
response is independent of its initial value, but the square of its
output linearizes with slope `2 × initial`. These ideal integrators have
marginal modes. The test concerns a finite-frequency response at the
selected state, without a claim of asymptotic stability.

```sh
out/mirch examples/behavior/phasors.cir
python3 examples/behavior/reuse.py out/mirch
```

[The replay](reuse.py) sends 144 edits through a single process and
interleaves nine deliberately invalid requests. Check every answer after
rejection, then recover all six original phasors with an unedited request.
