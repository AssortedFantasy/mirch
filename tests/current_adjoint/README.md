# DC current under a clamp

Hold 2 V across 1 kΩ. The voltage derivative with respect to R vanishes,
yet the current derivative is −2 µA/Ω and absorbed power changes by
−4 µW/Ω. Now hold **current** at 2 mA. The same resistance edit keeps
current fixed and changes power by **+4 µW/Ω**. Both the direct term
and the moving bias matter.

```sh
python3 tools/test.py current_adjoint
# Optional combined build and BSIM-CMG module
python3 tests/current_adjoint/check.py out/mirch --compact --osdi out/models/ng/bsimcmg.osdi
```

The [check](check.py) also reverses the MOS terminals and polarity,
ties controlled-source outputs, edits a shared mirror width and compares
with independently perturbed decks. For a drain fed from 0.6 V through
1 kΩ and a gate fixed at 0.8 V, KCL fixes the opposite supply current.
Power conservation gives P = (0.6 − 1000 Iᴅ) Iᴅ − 0.8 I(Vg). This check
uses both derivatives and changes the drain bias with geometry.

The synthetic 2 µm wide BSIM4 device gave 58.26480818 A/m
and 22.38306394 W/m for width. The 30 nm BSIM-CMG device gave
−891.0351425 A/m and −437.5959291 W/m for length. The largest relative
difference from complete solves at ±0.01% across EKV, BSIM4 and CMG was
8.5 × 10⁻⁹ or less. This tests the projection of the model equations.
Both calculations share the same model and bias solver.

The transpose solve uses the observation's state derivatives. A separate
weight multiplies the direct derivative of each observed terminal current,
before summing tied pins into circuit rows. The same weights combine
with the adjoint in the compact device estimates, so cancellation on a
current-driven terminal applies before checking stencil disagreement.
A MOS power probe includes gate and body current as well as the drain.
DC capacitors carry zero current. Transient and AC direct device-current
adjoints require additional derivatives of storage and small-signal laws.
