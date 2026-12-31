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

### Measure branches and pads

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/irregular.py --currents --wave --subdivide \
  --first 705 --seeds 32 --sizes 8 15 27 45 51 94 121 181 271 383 --jobs 14
```

Split the ground return into oppositely oriented parallel resistors
and reverse the voltage source on odd seeds. The original dense nodal
solution predicts both branch and pad currents, including two internal
meters. Each of the 1,280 decks also writes four 6,001-point traces.
Compare 17 times per probe in the file and the scalar results against
the dense solution. On Linux x86-64 the largest difference was 0.59 fA.
Omit `--subdivide` to remove the unloaded taps or `--currents` to
check voltage instead.

### Projection cost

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

## Refine a distributed route

```sh
python3 bench/spef/refine.py 4096 --width-ps 10
python3 bench/spef/refine.py 262144 --width-ps .01
python3 bench/spef/refine.py 131072 --width-ps .01 --split
```

[Generate SPEF](refine.py) for a 1 kΩ line with 100 fF to ground,
apply a unit ramp and leave the receiver open. Each tap has an equal
share of the capacitance. `--split` breaks every resistor into two
unequal pieces without adding storage. For a given tap count the
predicted voltages and area stay the same. Use `--save DIR` to keep
both files. Time includes generation, import, deck construction,
simulation and JSON consumption. The independent prediction runs last.

For n taps the modes are sin(jθ) with θ = (2k+1)π/(2n+1). Compare the
first tap at the end of the ramp and the receiver at 100 ps. The area
missing at the receiver after settling is the sum of each resistance
times all downstream capacitance, or 50(n+1)/n V·ps for this step.

Refinement drives the fast end of the spectrum as 1/n². On long
routes, compare the slow pole estimate to tr(C)/tr(G) and extend the
shift schedule to cover fast local charging. Carry the low word of
prefix and subtree sums when checking long paths. This keeps the path
length out of the first-order rounding term. For a residual column
proportional to 1 − exp(−t/τ), the difference between two ramps spaced
w apart peaks at 1 − exp(−w/τ) ≤ min(1,w/τ). Apply this bound separately
to the columns left over after the shared residual direction. The
variation check on reciprocal solves still counts the full column.

The short 10 fs ramp exposed a fallback to time stepping even with
the extended schedule when the column bound ignored ramp width.
On one Linux x86-64 run the last two commands used 126 modes each.
They took 14.48 and 14.12 s at 880 and 806 MiB peak RSS respectively.
Absolute discrepancies stayed below 0.17 pV and 9 × 10⁻²⁵ V·s. This
tests the lumped RC equations. A physical interconnect at these edge
rates can need inductance, propagation delay and frequency-dependent
losses.

## Replace a long wire by a wide load

```sh
python3 bench/spef/refine.py 5 --fanout 65535
python3 bench/spef/refine.py 10 --fanout 29127
```

Replicate the ladder, sharing its first tap. The first resistance
divides by the branch count and its capacitance multiplies by the
same count. KCL gives exactly the original response on every arm.
The test still uses the first and last tap predictions above.

A serial binary64 dot product and a long sum of children at the hub
lost enough precision to reject the fast path on the larger examples.
Correcting only one of those sums left the 65,535-arm case unresolved.
Use a balanced dot product with short independent sums and compensate
the transpose tree sweep. In one Linux x86-64 run the two examples
used 5 and 10 modes for 262,141 and 262,144 retained nodes, respectively.
The larger absolute voltage difference was 0.34 fV. These arms have
identical parameters. Changing a single wire can excite extra modes.

## Change the extraction granularity

```sh
python3 bench/spef/refine.py 24 --fanout 432 --split --width-ps .01
OPENBLAS_NUM_THREADS=1 python3 bench/spef/irregular.py --subdivide --jobs 8 \
    --sizes 8 27 51 94 181 271 --first 231 --seeds 20
```

Repeat the second command with `--first 317` for the ARM64 set.
The reference solves the original nodal system. The simulator gets
the same resistances split into random pieces spanning six decades
of weights, reversed and shuffled. These extra nodes carry no
current source, measurement or storage. In a component with at least
512 free nodes, [collapse the series paths](../../src/extraction/rc_series.hpp)
before allocating the Krylov workspace. Preserve intermediate taps
that carry a current, connect a capacitor or have a probe. A resistor
between observed nodes remains a resistor. The original deck, including
its node and edit names, remains available for later queries.

On `b4a1414` the first circuit exceeded the projection error budget.
At default tolerances, time integration then missed the voltage
prediction by 211 nV. A sweep of 240 variants per machine with a
32-step limit encountered 12 such fallbacks on each of Linux ARM64
and x86-64. After collapsing the series paths, all 480 used the
checked projection. The two subdivided random sweeps above covered
960 circuits with 1,450,252 resistors and 65,280 samples. Their largest
voltage difference was 0.066 pV. The [loaded-tap check](../../tests/extracted/forest.py)
in the default suite puts a current, a voltage probe and a capacitor
at different points along a 1,000-resistor route.

For a single uniform line, the zero transverse mode of the coupled
array suffices. With no lateral capacitor, only the fixed-open axial
sines remain. The same run of `refine.py 262144 --width-ps .01` now
took 4.47 s end to end (1.39 s from launching Mirch), compared with
14.48 s through the general projection on the same Linux x86-64 host.
The two voltage predictions agreed to the last printed digit with
the axial sum. The independently calculated charge-delay area differed
by 8.3e−25 V s. This comparison shares the mode formula. To exercise
different mathematics, [split one resistance](../../tests/extracted/forest.py)
and retain the now irregular chain on the projection path.
