# Irregular RC networks

[Generate the circuits and check the nodal solution](README.md#mix-plates-pads-and-current-pulses).
All times and memory measurements below are for individual runs.

Two changes make this family less expensive to solve.

- A difficult shifted solve can factor `G + C/s` directly. Try this
  after 20 iterations with diagonal-capacitance preconditioning. Keep
  both plates, reuse the symbolic fill and retain the iterative path
  when the union graph is too dense.
- A vector in `ker C` is constant on each floating capacitor island.
  With `L` expanding island voltages, the Gram matrix of these static
  directions in the resistive metric is `Lᵀ G L`. This is just a
  [contracted resistor graph](../../src/extraction/rc_metric.hpp).
  Project these directions out while building the basis. Keep the
  instantaneous response and check residuals on **all** original nodes.

On Linux x86-64, `a77dd79` used SDIRK2 on 18 of 108 cases. With these
changes all 108 used projection. The largest difference from the dense
reference among 7,344 samples was 0.89 pV. These cases have 53, 151 and
271 internal nodes. Use `--first`, `--seeds` and `--sizes` to change
the population, and `--keep out/decks` to save the actual inputs.

To measure the cost of retaining the modes, save a hot
[175 × 175 grid](grid.py) with `--save out/grid` and time
`out/mirch run out/grid/grid.cir --extract --json` separately. On Linux
x86-64, rotating the projected basis in tiles, releasing shifted factors
after the last projection and retaining just the requested voltages
reduced peak RSS from 316 MiB (`6e4eca4`) to 221 MiB. The five results
were identical. The full residual still uses every node.

The lifted eigenvectors are only approximately orthogonal. A second
projection of the missing forcing kept all 448 cases below on the
continuous RC paths (largest sample difference 2.72 pV on Linux
x86-64). Three had fallen back to SDIRK2 on `cff3891`. With the second
set of sizes and seeds, a further 320 cases differed by at most 3.03 pV.
Both tests use the same full residual limits.

```sh
export OPENBLAS_NUM_THREADS=1
python3 bench/spef/irregular.py --first 9 --seeds 28 --sizes 52 135 260 401 --jobs 8
python3 bench/spef/irregular.py --first 71 --seeds 16 --sizes 49 109 257 384 513 --jobs 8
```

On targets where `long double` has only 53 significant bits,
[check the residual](../../src/extraction/rc_metric.hpp) with two
binary64 words. Retain the low part through the subtraction of
`tau u` and through the plate correction. The residual still tests
the lifted modes against the original capacitors. A differential
sensor across a bare resistor can have **no** dynamic response. Try
the static solution in that direction and charge all the missing
forcing to its error allowance. The [regression](../../tests/extracted/forest.py)
checks 184.5 mV across a 123 Ω current sensor while its supply moves.

In a Linux x86-64 build with the RC module compiled using binary64
in place of extended precision, 82 of the initial 108 cases used
time integration on `888e624`. With the second word, direct reciprocity
and the static sensor check, all 840 cases in the following sweep
used continuous responses. The largest difference was 1.90 pV.
The substitution leaves the host ABI unchanged.

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/irregular.py --sizes 52 53 135 211 271 --seeds 42 --jobs 8
```

## Change the hardware and the network size

After the 840-case sweep, these are three further sets of holdouts.

```sh
export OPENBLAS_NUM_THREADS=1
python3 bench/spef/irregular.py --jobs 8 --sizes 38 48 49 59 141 301 411 517 --first 89 --seeds 16
python3 bench/spef/irregular.py --jobs 8 --sizes 201 353 593 719 --first 120 --seeds 8
python3 bench/spef/irregular.py --jobs 8 --sizes 610 777 --first 130 --seeds 12
```

On `536ada2`, the first two sets exposed three SDIRK2 fallbacks on
AMD x86-64 and two on ARM64, in 640 runs per machine. The largest
discrepancy was 23 nV. Pass `--error-v 1e-6` to collect those results
on the earlier revision. At 150 modes the allowed off-diagonal entry
was small but the sum of their squares still mattered. Divide that
entry threshold by the order so the Frobenius norm is at most one
machine epsilon times the trace. The lifted answer must still pass
the same checks in the original circuit.

All three sets then used continuous solutions on both architectures.
The largest discrepancy over 50,048 samples on each was 0.25 pV on
ARM64 and 0.26 pV on x86-64. Including the initial 840 cases, the
x86-64 replay with a binary64 RC module differed by at most 0.21 pV.

The more accurate eigenvectors also exposed a conservative estimate
on a differential settling test. After a ramp, each physical pole
and its interpolant in a rate interval `[a,2a]` decays at least as
fast as `exp(-a t)`. Each interpolation weight is at most twice its
source mass. Count the smaller of this absolute tail and the uniform
compression bound when **all** remaining measurements start late.
Preserve independent uncertainty, however small. This recovers the
[settling measurement](../../tests/extracted/forest.py) through the
±10 aV band on two skewed ladders. It checks cancellation in this
ideal circuit, where the DC difference vanishes exactly.
