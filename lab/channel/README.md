# Peak receiver voltage over every bit history

This standalone experiment solves the [lossless line problem](../../docs/research/histories.md)
with an optional piecewise-linear clamp, nonintegral round-trip delay and finite
edges. It returns a bit string, the exact sample it produces and an upper bound
covering every finite length. It can also prove the exact supremum, which a
finite input may only approach.

For multiple lanes, shared clock jitter and an entire sample window, see
[the receiver eye](eye.md).

Run with Python 3.10 or newer from the repository root.

```sh
python3 lab/channel/peak.py
python3 lab/channel/peak.py --clamp 25
python3 lab/channel/peak.py --clamp 25 --trip 7/10 --ramp 1/4 --phase 3/20 --tolerance 1e-12
python3 lab/channel/peak.py --clamp 25 --trip 7/10 --ramp 1/4 --phase 3/20 --bits 256
python3 lab/channel/check.py
```

All times are fractions of a bit period. Start from rest, drive 0 or 1 V and
sample at `--phase` after the last bit boundary reaches the receiver. Ideal
edges take the new value at the boundary. Linear edges start there and occupy
`--ramp` periods. The defaults are `--trip 1 --phase 1/2 --ramp 0 --z 50
--source 50/3 --load 150`, with resistances in ohms and no clamp. The optional
shunt draws `max(0,v-threshold)/clamp` amperes with `--threshold 0.9` V.

JSON voltages are exact rational strings. The default search stops within
1 mV or returns `unresolved` and exit code 1 after `--limit` bits (default 256).
`--bits N` instead maximizes over exactly N bits. In either mode `peak_V` is
attained from rest by `bits`, `upper_all_lengths_V` covers every length and
`gap_V` is their difference. A null `exact_supremum_V` means the solver has
only an enclosure. Invalid input exits 2.

## What changes the answer?

| Line | Witness | Sample (V) | Proved supremum (V) |
| --- | --- | --- | --- |
| Default | 10101 | 1.19970703125 | 1.2 |
| 25 Ω clamp | 1101 | 1.0116 | 1.0125 |
| Same clamp, trip 0.7, ramp 0.25, phase 0.15 | 1111111101011 | 0.9216562499997696 | 0.92165625 |

Alternating `0101` only reaches 1.008 V on the clamped line. Another tempting
shortcut is to choose each echo's input independently. Try `--source 1 --load
5000 --trip 1/2 --phase 1/2 --ramp 1/10`. The invariant alone allows an
upper bound above 17 V after the first bit. Two bits suffice to prove
10000/5151 V (about 1.94 V) is the maximum. Neighboring echoes reuse a bit.

## Why the proof works

1. At launch time `t`, let `u` be the drive and `r` the reflected wave from
   one round trip earlier. With line impedance Z and source resistance S, the
   incident wave is `a = (Z u + (S-Z) r)/(S+Z)`. The receiver voltage v solves
   `(2a-v)/Z = v/load + clamp_current(v)`. The next reflection is `v-a`.
   The map is continuous and affine on each side of the clamp knee.
2. Enclose every reflection in an interval I containing zero. Allow every
   drive from 0 to 1 V. The incident wave then fills an interval whose endpoints
   are affine functions of I's endpoints. The extrema of the next reflection
   occur at those endpoints or the clamp knee. Solve the candidate pairs of
   linear endpoint equations, include the zero initial state, and recheck the
   actual extrema for closure before accepting I.
3. Trace back from the sample by whole round trips. Group all launch times in
   each bit, including empty groups. For predecessor bit p and selected bit b
   this entire group has a known drive at each launch. Compose the reflections
   chronologically into a map T of the incoming wave. Empty groups pass that
   wave through. The group containing the sample outputs v on its last echo.
4. Store two curves F, indexed by predecessor bit. Each gives the best terminal
   voltage over the suffix as a function of its incoming wave. Prepending one
   bit updates `F_new[p](r) = max_b F[b](T[p,b](r))`. Start with the sample
   group alone and maximize its output over b. Keep all preimages of slope
   changes and all branch intersections, using exact fractions. Only redundant
   collinear points can disappear.
5. After N groups, `F[0](0)` is the exact N-bit optimum from rest. Reconstruct
   the witness by walking forward, choosing a bit whose remaining optimum
   still equals that value. The largest ordinate on either curve bounds
   *every* finite length. Longer histories enter with some predecessor and
   some wave in I. Shorter histories can be padded with leading zeros.
6. A rational trip P/Q in lowest terms repeats its echo schedule every P bits.
   Test one and two such periods for `F_new = A + B F_old` over both complete
   curves, with the same A and `0 <= B < 1`. Composition of the input with T
   and maximization both commute with this output transformation. Every
   repetition therefore applies the same contraction again. The subsequence
   of optimal samples converges to `A/(1-B)`. Leading-zero padding makes the
   full sequence nondecreasing, so this limit is its exact supremum.

For the off-grid 256-bit case there are 365 launch times and at most three
knots per stored curve. Work depends on echoes, curve sizes and rational bit
lengths. There is no uniform small bound on these costs here. A very short
round trip can require many echoes even in one bit. A failed repetition test
leaves the interval proof intact. This method covers one lossless line with
memoryless terminations and a specified sample phase. Receiver capacitance
would require more state. Intersample peaks remain outside this query.

## Reproduction and checks

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
python3 lab/channel/check.py --benchmark
python3 lab/channel/check.py --ngspice out/references/bin/ngspice-47 --show
```

At revision `19cf01e` on x86-64 Linux with CPython 3.12.3 the two off-grid
queries above took 26.680 ms median (25.654–28.192 ms) and 55.418 ms median
(53.725–56.529 ms), respectively. Child peak RSS across both was 16,640 KiB.
Seven interleaved launches each included argument construction, a fresh
Python process, bound checks, witness recovery, shutdown and JSON consumption.
Caches were uncontrolled. Scoring ran separately. These timings describe
this tool alone.

The independent forward evaluator uses current balance at both ends. The
checks enumerate the three four-bit cases and eight eight-bit cases, verify
short bounds against longer histories and replay the 256-bit witness. Six
ngspice 47 transients replay the three table witnesses using distributed
T lines at 1 ns per bit with maximum steps of 4 ps and 1 ps. For the aligned
ideal inputs the decks use 125 ps ramps, which leave every relevant launch
sample on a plateau. The off-grid deck uses its actual 250 ps ramps. Largest
observed discrepancy was 5.4e-15 V rounded up, within the 10 µV check. This
validates those samples only. The executable SHA-256 was
`485112f15405fbf9a18ac7b82d2604e8ae5f58ae1fe06ed13e71deaa2e7e7be8`.
