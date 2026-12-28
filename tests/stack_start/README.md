# What voltage starts a floating NAND stack?

At `47fcc29` the [two-input NAND](nand.cir) failed to start with
`E_SINGULAR`. The ideal model has no subthreshold conduction. With
both inputs low, neither series device fixes the midpoint voltage. A
DC measurement still reports that voltage as undetermined.

For the default transient start with storage Mirch assumes **zero initial net charge**
on each [proven off-state stack node](../dc/README.md#a-floating-stack-can-still-have-a-determined-output).
This is one possible history. A previously written bit can have another.
No conductance is added. Use a [prebias](../prebias/README.md) to test
a different history or model the actual leakage path.

Partition the linear capacitance matrix into free and known coordinates.
Solve C_FF v_F = −C_FK v_K, including overlap and mutual capacitors.
The implementation checks for a positive vector w with C_FF w positive.
That test excludes a component with a floating common voltage. For the
grounded capacitance Laplacian the inverse is nonnegative, so if the
charge residual is bounded in magnitude by a C_FF w, the voltage error
is bounded by a w. Mirch checks this estimate against the voltage
tolerance, verifies strict cutoff again and checks the original DC
equations. An unanchored capacitive island or a charge solution turning
on a channel fails explicitly. Sensitivity needs a separate derivative
of the startup equations and currently declines these cases.

At 20 ps the input has risen to 0.2 V, below the 0.45 V threshold.
Conservation of charge requires mid = 0.2 V × 1 fF / 1.5 fF = 133.333 mV.
An initial 300 mV prebias instead gives 433.333 mV. A second circuit
with two floating nodes tests the coupled 2 × 2 system. The JSON result
lists the assumption and resolved voltages in `stats.stack_start`.

A loaded output needs a separate bias solve. After a singular DC solve
Mirch can temporarily hold candidate nodes fixed, then remove the holds,
recheck cutoff and verify every original KCL and voltage equation. It
checks each candidate's incident devices. Other device laws can be
present elsewhere in the circuit. Any candidate with a DC load or
driving a gate or other control is excluded even at zero control slope.
At `32e3ff7e` a buffer on input A or a reverse-biased diode from ground
to A caused `E_SINGULAR`. Both now preserve the predicted midpoint of
133.333 mV at 20 ps. A voltage buffer of gain two reads 400 mV then.
The test adds a 100 kΩ load and 10 Ω supply wire. Both pull-ups start in
triode. Their summed drain current must equal the load current and the
current supplied by Vdd. Mirch gives 1.793827 V and 17.93827 µA while the
midpoint prediction at 20 ps remains 133.333 mV.

The [multiplier regression](../dc/stacks.py) removes every specified
capacitor voltage from a 4 × 4 Wallace tree. Directed logic and BDF start
the same 36 stack nodes at zero net charge. After changing both operands
from 0 to 15, each product bit at 3 ns agrees with 225 (11100001₂)
to within 4 µV of its expected rail.

## No midpoint storage

Remove the overlap capacitances and both `v(mid)` probes from
[nand.cir](nand.cir). The output is still determined. The midpoint
has no charge history, so even holding its starting voltage constant
until a channel turns on can cause a singular Newton step later.

For two level-1 channels of the same polarity without body effect,
the sum of outward currents increases monotonically with midpoint
voltage. The two exterior terminal voltages bracket a current balance.
Mirch solves this one equation by bisection during each nonlinear
trial. If a range of voltages works, both currents vanish there.
Within the bracket Mirch uses its low end for nMOS and high end for
pMOS. The choice cannot carry current to any other node. A completely
empty Jacobian row and column get a unit diagonal only for the Newton
correction. The original device laws and current balance checks still
apply, with no extra conductance.

This requires an unobserved, isolated midpoint. A probe of its voltage
or a full trace gets `E_SINGULAR`. Select specific output probes or
add actual storage or leakage. The result reports the affected names in
`stats.dc_floating` and the choice in `stats.stack_gauge`. Adjacent
storage-free midpoints and sensitivity of these starts remain unsupported.

The [regression](check.py) gets a 161.8882 ps falling edge with SDIRK2
and BDF. Adding 0.001 fF to ground gives 161.8893 ps. With two equal
transistors across a fixed 1.8 V, series current must be zero with one
device off. When fully enabled, equating saturation and triode currents
gives β × (1.8 V − 0.45 V)² / 4 = 1.0125 mA. SDIRK2, BDF and trapezoidal
integration recover both currents for nMOS and pMOS pairs.

## When neutral charge conflicts with DC

Start the NAND with just the upper gate high. Zero net charge predicts
1.2 V at the midpoint. The upper transistor would conduct because its
gate is 0.6 V above the midpoint, above its 0.45 V threshold. Mirch
reports `E_IC`. Prebiasing the midpoint to 1.6 V is consistent and
leaves the original device physics intact. A different circuit with
an additional 1 fF from the midpoint to the supply also permits a
neutral start, now at 1.8 V × 2 fF / 2.5 fF = 1.44 V.

```sh
out/mirch run tests/stack_start/nand.cir
out/mirch tests/stack_start/nand.cir --record
python3 tests/stack_start/check.py out/mirch
python3 tests/dc/stacks.py out/mirch
```
