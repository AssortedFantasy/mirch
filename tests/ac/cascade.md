# Addressing a trillion RC sections

Mirch can connect a repeated ladder to a larger AC circuit without
materializing its internal nodes. A tap is an ordinary node. A sparse edit
replaces R, C or both in one section.

```sh
out/mirch tests/ac/trillion.cir
out/mirch tests/ac/trillion.cir 'bus[500000000001].c=50p'
out/mirch --inspect tests/ac/trillion.cir
```

The [example](trillion.cir) models 10¹² series resistors of 1 nΩ each
with 10⁻²¹ F to ground after each resistor. Two adjacent sections have
larger R and C. At 10⁶ rad/s the open far end reaches 0.871470461 V
magnitude. Restoring both sections gives 0.925662635 V.

## Connecting the ports

```text
Vin src 0 0 ac 1
Rdriver src in 50
.cascade bus in out sections=1000000000000 r=1n c=1e-21
.tap bus 500000000000 sense
.edit bus 500000000000 r=100 c=200p
Rtap sense 0 10k
Cload out 0 1p
.ac freq=159154.94309189534
.measure gain v(out) mag
.measure phase v(sense) phase
.measure source i(Vin) real
```

Section i connects node i−1 to i through R and shunts i to ground with C.
The declared endpoints are 0 and N in this numbering. The actual ground
node in a netlist is still named `0`. Each interior index may have one
`.tap`. Its name can appear in any other ordinary device or voltage probe.
For a current measurement insert a zero-volt sense source in series with
the desired load and use `i(Vsense)`.

- Give the cascade a unique name without dots or brackets. N may range
  from 1 to 2⁵³−1. All R and C values must be positive.
- At most one `.edit` is allowed at each index from 1 through N. Missing
  fields inherit the nominal value. Parameters work in all numeric fields.
- Command-line or batch overrides accept `bus.r`, `bus.c`, `bus.sections`,
  `bus[17].r`, and `bus[17].c`. Indexed overrides use 1-based decimal
  integers without leading zeros. They can create a new edit or replace
  one field of an existing edit. Quote brackets in a shell.
- Use a flat deck with `.ac`. The first version excludes `.parallel` and
  `.subckt`. Multiple cascades may share terminals and taps. A DC bias
  calculation, when needed, uses the total resistance between exposed ports.

## How the solver composes sections

A reciprocal two-port segment between exposed nodes has equations
`Iin = Y Vin + T Iout` and `Vout = T Vin − Z Iout`. Iout flows into the
downstream network. For one RC section with `y = jωC`, the coefficients
are `(Y,Z,T) = (y,R,1)/(1+Ry)`. For segment A followed by B,

```text
d = 1 + ZA YB
Y = YA + TA² YB/d
Z = ZB + TB² ZA/d
T = TA TB/d
```

The real part of ZA YB is nonnegative for passive RC sections.
When the gain is close to one, the implementation also propagates
`δ = T−1` using `(δA + δB + δA δB − ZA YB)/d`. This preserves loading
that would round away during repeated doubling. For strong attenuation
it propagates T directly. A segment with gain, impedance or admittance
outside the supported floating-point range reports `E_AC_RANGE`.
The [Python experiment](../../lab/cascade/README.md) keeps log gain for
isolated ladders even when the terminal voltage underflows.

Between named taps, Mirch combines power-of-two runs and sparse edits.
For N sections and M edits plus taps, this takes O((M+1) log N) arithmetic.
Only taps add exposed nodes. The cost of solving the exterior circuit
depends on its topology.

- **ac-cascade-tree** eliminates a passive RC tree from the leaves,
  including each forward-facing segment loaded by downstream admittance U.
  The voltage ratio is `T/(1+ZU)`. The input admittance is
  `Y + T² U/(1+ZU)`. A second pass reconstructs voltages and currents.
  Verify every segment equation and both KCL components before answering.
- **ac-cascade** stamps one extra complex current per exposed segment
  into the general AC matrix. The current unknown avoids subtracting
  nearly identical voltages across short segments. Cyclic networks,
  reverse drive, multiple sources, and biased nonlinear loads use this
  path. `--generic` forces this matrix solve while retaining the compact
  two-port representation. To compare against full expansion, generate
  the individual R and C devices as well.

## Stress case and measurements

A load at every tap can erase the advantage. In an early direct CLI probe,
the original sparse ordering at `3a0b7ca` took about 590 ms for 2,048
sections, and 16,384 exceeded a 10 s timeout. Numbering all exposed voltages
ahead of all section currents produced excessive fill. Two remedies landed.
The tree method now accepts directional two-ports and sparse LU preserves
narrow layers. Use the last cold benchmark command with `--tap-strides 1`
to stress both methods.

The [full cold trials](compact.jsonl) used the same [timing and error
contract](README.md) as the expanded ladder. Each cell is median milliseconds
from five interleaved fresh processes, including launching the Python
generator and consuming the four components of voltage and current.
The nominal ladder totals 1 kΩ and 1 nF. Loaded rows add one 10 MΩ resistor
at every Kth internal node. All 110 runs passed, with load cases checked
by independent backward application of Ohm's law and KCL. The run used
revision `a50d6c7`, default Makefile flags and GCC 13.3 on a shared host.

| Sections | Load stride K | Compact tree | Compact matrix | Expanded tree | Expanded matrix |
|---:|---:|---:|---:|---:|---:|
| 100,000 | none | 32.52 | 38.29 | 334.3 | 379.7 |
| 10¹² | none | 31.60 | 27.63 | unrun | unrun |
| 16,384 | 8192 | 32.72 | 30.30 | 60.49 | 73.25 |
| 16,384 | 128 | 30.97 | 34.42 | 57.45 | 78.50 |
| 16,384 | 8 | 34.55 | 44.78 | 60.84 | 76.06 |
| 16,384 | 1 | 59.39 | 96.91 | 79.01 | 91.43 |

At 100,000 sections the compact tree took 27–34 ms with a peak child
RSS of 18 MiB and ≤1.2e−16 V error. The expanded tree took 277–370 ms,
110 MiB and ≤4.2e−13 V error. This comparison changes the input
representation. Recovering identical runs from a flattened network
would have to pay at least for reading it. With every tap loaded, the
two matrix timings overlap, and neither wins clearly.

The [edit sweep](edits.jsonl) moves two adjacent replacements to 1,022
seeded positions, starting and ending at nominal. The independent
[reference](../../lab/cascade/reference.py) evaluates closed-form
matrix powers around each replacement. Check complex midpoint voltage,
far voltage and source current in every case within 1 pV and 10 fA.
All 10,240 cases passed. Maximum errors were 5.56e−16 V and 7.05e−19 A.
Five 1,024-case batches took a median 116 ms (78–165 ms). Five with
`--reuse` took 136 ms (82–174 ms). Snapshot reuse still rebinds every
cascade. Timing spread prevents a speed conclusion for reuse.

```sh
python3 tests/ac/ladder.py --compact --sizes 100000 --reps 5
python3 tests/ac/ladder.py --compact-only --sizes 1000000000000 --reps 5
python3 tests/ac/ladder.py --compact --sizes 16384 --tap-strides 8192 128 8 1 --reps 5
python3 tests/ac/sweep.py
```

Use `--compact-only` for very large N and omit `--tap-strides` when even
the O(N) backward reference would be infeasible. The edit sweep includes
Python worker launch, input generation, simulator shutdown and JSON
consumption. Reference generation and scoring are outside the clock.
