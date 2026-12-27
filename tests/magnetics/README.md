# Coupled linear windings

```sh
python3 tools/test.py -j3 magnetics
out/mirch inspect tests/magnetics/three.cir K13
out/mirch run tests/magnetics/three.cir
```

The [three-winding deck](three.cir) fixes the branch currents at 2, −1
and 0.5 A. Its inductance matrix in mH is

```text
 1       1     −0.75
 1       4      1.5
−0.75    1.5    9
```

The linkage vector is (0.625, −1.25, 1.5) mWb-turn. The stored
magnetic energy is ½ iᵀLi = **1.625 mJ**. The [stamp test](check.cpp)
checks each entry of the negative flux Jacobian, the linkage and the
energy for both signs of the current. It exercises ordinary assembly,
alternating output buffers, the compiled sparse matrix and the transpose
product. Declaration order cannot change whether a K term is applied.

## Why pairwise checks fail

Suppose three 1 H windings have k₁₂ = k₁₃ = 0.8, with k₂₃ omitted.
Currents (1, −0.8, −0.8) A would store −0.14 J. Each pair alone passes
the magnitude test. The [validator](../../src/magnetics.cpp) factors
the complete normalized matrix with missing pairs set to zero. It
eliminates the largest remaining diagonal and tests the entire remaining
block for zero at a null pivot. The working precision is long double.
It treats pivots up to half a binary64 epsilon as numerically zero,
allowing residual entries of one epsilon. This accepts 0.6 and 0.8 at
the semidefinite boundary. The calculation leaves the declared
coefficients intact.

At DC each ideal winding is a short. With prescribed currents, a singular
inductance matrix additionally requires the solved terminal voltages to be
in its range. For two equal, perfectly coupled windings with positive
polarity this requires equal voltage. Driving just one through a resistor
from a nonzero DC voltage with both currents prescribed zero fails that
test. A continuous ramp from zero can start consistently.

AC without DC bias can bypass the DC check for ideal loops. Place a 1 V
source across each winding of a perfectly coupled 1 mH and 2 mH pair at
100 Hz. The voltage ratio is impossible. Rounding √2 in the matrix once
produced a plausible solver status with **2.64 × 10¹⁵ A** in the primary.
The solver now propagates terminal incidences through the energy
factorization. Dependent null rows after contracting ideal voltage sources
mean a zero-flux current could circulate without changing KCL. The solver
returns `E_SINGULAR` even if the excitation satisfies the voltage ratio.
The check also finds loops shared by two separate transformers.

## Why the corner solve needs both windings

In the [ramp test](check.py), a 1,000 A/s change of primary current slope
drives 1 mH and 4 mH windings with k = −0.5. The open secondary sees
a −1 V jump. With a resistive load its voltage must instead be continuous.
Its slope change cancels the mutual voltage. This leaves an instantaneous
primary inductance of 1 − 1²/4 = 0.75 mH. The [corner solver](../../src/corner.cpp)
keeps the coupled current slopes as unknowns, including the loaded winding
inside a resistive island. The same equations recover algebraic voltages
during projection.

Electrical islands still need a reference even when magnetically linked.
A perfectly coupled group can leave the circuit singular. Adding a
reference or series resistance changes the circuit and requires a physical
justification. Native K assumes constant reciprocal linear inductances.
Saturation, remanence, frequency-dependent loss and insulation lie outside
this model.
