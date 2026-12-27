# Device stamp checks

Run `make out/check-device && out/check-device`. The checks compare
terminal currents, stored charge and derivatives with independent limits.

## Saturating coil

For flux `L0 Isat tanh(i/Isat)` the incremental inductance is
`L0 / cosh²(i/Isat)`. At twenty times the saturation current the flux
rounds to its limit in binary64. Differentiating via the rounded value
then gives zero. Evaluate the derivative from the bias instead. With
`l0=1`, `isat=1m` and 20 mA bias the reactive impedance at 1 GHz is
106.773 nΩ. The AC stamp, compiled sparse matrix and adjoint must all
retain this slope on either polarity. A small-signal check does not
establish accuracy for transient increments below the resolution of flux.

## Electrothermal diode

At 15 K with `is=1e-14`, `eg=1`, `n=1`, `xti=0` and `tnom=27`, the
reverse saturation current alone underflows in binary64. A forward bias
of 0.899 V still gives 7.184 × 10⁻³² A. Combine the temperature and bias
exponents before evaluating the forward current. Check both sides of
700 thermal voltages, where the previous code switched formulas.
This exercises the declared equations outside the usual operating range.
Measured device validity at cryogenic temperatures remains untested.

## Channel reversal

With equal drain and source biases the EKV-like channel current must
vanish. A fused multiply-subtract of two equal charge squares left a
25.37 fA residual for one million parallel 10 µm × 1 µm devices at
1.2 V gate bias, even though a 1 aV drain signal should drive only 2 fA.
Near zero drain bias evaluate the softplus difference as a log ratio,
using the actual drain-source voltage as the input. The checks cover both
polarities at weak inversion, threshold and strong inversion.
