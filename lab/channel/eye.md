# Which clock phase can the receiver trust?

Two traces share a clock. One carries data. The other can switch on any
bit. If the worst possible low stays below the worst possible high, a
threshold exists between them. Can a faster edge destroy that opening?

```sh
lab=lab/channel
python3 "$lab/eye.py" "$lab/pair.json" --summary
python3 "$lab/eye.py" "$lab/pair.json" --independent --summary
python3 "$lab/eye.py" "$lab/pair.json" --ramp .05 --jitter .05 --aperture .85 1.30 --summary
```

The [pair](pair.json) has 25 Ω drivers, 35 Ω loads and two lossless modes.
The 60 Ω even mode takes 0.70 bit periods (UI) and the 30 Ω odd mode
takes 0.60 UI. The receiver gets half of each response to the data drive
and half their difference for the neighboring trace. That aggressor
launches 0.40 UI later. These are synthetic electrical parameters.

| Launches and receiver | Largest low | Smallest high | Opening |
|---|---:|---:|---:|
| Shared clock, 0.15 UI ramps, ±0.15 UI jitter, sample anywhere in 0.95–1.20 UI | 238.652 mV | 344.681 mV | +106.028 mV |
| Same with independent clocks | 312.071 mV | 271.262 mV | −40.809 mV |
| Shared clock, 0.05 UI ramps, ±0.05 UI jitter, sample anywhere in 0.85–1.30 UI | 325.325 mV | 258.008 mV | −67.317 mV |

Each rounded level is within 1 µV of the corresponding all-history
extreme. Opening is high minus low. A 290 mV threshold with 50 mV margin
on each side works in the first case. The second case allows the two
drivers to choose opposite clock errors in the same bit.

In the third case, sampling only the two ends of the window gives
openings of **452.78 and 456.91 mV**. Both miss a pulse inside the window.
Replay the actual high that falls to 258 mV at 1 UI using Mirch.

```sh
python3 lab/channel/eye.py lab/channel/pair.json --ramp .05 --jitter .05 \
    --aperture .85 1.30 --deck high | out/mirch run -
```

Even at one fixed sample, testing all corners of the launch times can
fail. Use `--ramp .05 --aperture 1.07 1.07` with the original ±0.15 UI jitter.
At either jitter endpoint the data's first arrivals have settled. The two
aggressor arrivals see the same bit, both old or both new. With direct
weights 84/323 and 42/143 the aggressor contributes at most 33.65 mV in
magnitude. The remaining echoes of both lanes together contribute under
67.35 mV in magnitude, by geometric summation. Thus a low stays below
102 mV and a high above 451 mV at every such corner. A legal **+0.02 UI**
shift puts the early aggressor mode on the new bit while the other mode
still sees the old bit. The eye closes again.

## Where could we move the sample?

Require a low at or below 240 mV and a high at or above 340 mV.
Search the same 0.85–1.30 UI aperture for **every** phase meeting
both requirements on the fast bus.

```sh
python3 lab/channel/eye.py lab/channel/pair.json --ramp .05 --jitter .05 \
    --aperture .85 1.30 --mask .24 .34 --summary
```

The acceptable set has two pieces. Intervals [0.85, 0.98547] and
[1.16601, 1.30] UI are safe under this model. Every phase from
0.98548 through 1.16600 UI can fail. A receiver needing a 0.10 UI
window could choose [0.87, 0.97] UI. JSON gives exact endpoints in
`guaranteed_UI` and `possible_UI`. The first is an inner bound. The
second includes every acceptable phase. The summary rounds guaranteed
windows inward and possible windows outward. A phase between those sets
needs more evidence. The voltage tolerance imposes no direct limit on
time uncertainty. A flat response close to either voltage limit could
leave a wide range unresolved.

Inside each interval between sample corners, every word and clock
policy from the search below gives an affine voltage. A mask is an
intersection of affine inequalities there, hence a single interval or
empty. Compute it without enumerating possible words. If the worst word
at the left end fails, hold that word as time moves right. Shifts at a
jitter limit stay there. Interior shifts follow the same ramp knots.
The policy remains feasible through the interval. Its straight line
either rules out the entire interval or cuts away a prefix ending at an
exact voltage crossing. Repeat at that crossing with the new worst word.
Apply the same test from the right and intersect the low and high sets.
Each cut settles one policy for the remaining interval. The policy count
is finite but can be large. Tighten both voltage requirements against
the worst omitted echoes for the inner bound, then relax them by the
most favorable echoes for the outer bound.

Connecting worst values at adjacent corners can miss **an entire safe
window**. In [check_windows](check_eye.py), two matched line responses
and a third with opposite weight give the disturbance
`4 (t−1) (a₀−a₋₁)` V on [7/8, 9/8] UI, with independent aggressor bits
a₀ and a₋₁. Data levels are 0 and 0.5 V. Worst interference at either end
is ±0.5 V. Despite no intervening ramp corners, the 0.125 V / 0.375 V
mask is met throughout [31/32, 33/32] UI.

## Run a different channel

For arbitrary small networks of resistors, sources and lossless lines,
[read a Mirch circuit directly](network.md). That route uses the same
clock and mask calculation with a different proof for the returning waves.

Edit the JSON or call [solve](eye.py) from Python. Each lane supplies
independent binary 0 V or 1 V data. Its edge at bit i starts at
`i + skew + shift[clock,i]` and ramps linearly over `ramp` UI. Both
directions have the same duration. Each shift lies in the closed jitter
interval. Lanes with the same clock share a shift at each bit. Different
clocks and different bits vary independently. Require positive ramps and
`ramp + 2*jitter <= 1` to avoid overlapping edges.

The aperture is measured from the nominal launch of bit zero. Set
`target` to the lane whose bit zero the receiver should recover. Each
mode is a line with flight time `td` in UI and resistances `z`, `source`
and `load` in Ω, all positive. Sum its far voltage times signed `gain`
over every mode and lane. Supply an appropriate linear model. This
calculation assumes no package feedback, dispersion, clamping, receiver
capacitance, coding constraints or clock recovery. See the
[clamped-line experiment](README.md) for a nonlinear single-phase case.

- Omit `--summary` for exact rational strings. Each witness gives a sample
  phase, one word per lane spanning indices `first` through `last`, and
  one shift per clock at each index. A late sample can depend on bits
  **after** the target. `low.bound_V` is an upper bound, `high.bound_V`
  a lower bound. `opening_V` encloses their true difference.
- `--prior N` considers exactly N earlier bits, starting from zero, with
  no discarded arrivals. Otherwise the bounds cover arbitrarily long
  histories. `--limit N` caps the preceding bits, default 256. Exit 1
  means a level gap exceeds `--tolerance` (default 1 µV). A negative
  opening can still be a successfully answered question. Invalid inputs
  or exceeding 4,096 bit intervals or echoes per mode exit 2.
- `--deck low` or `--deck high` emits a native replay of one witness at
  1 ns/UI. The replay rounds inputs to floating point. A waveform alone
  cannot establish the all-history bounds.

## Why the search works

1. Each mode's first amplitude is
   `gain × Z/(S+Z) × 2L/(L+Z)` for source S and load L. Subsequent
   arrivals come every two flights with ratio
   `q = (S-Z)/(S+Z) × (L-Z)/(L+Z)`. Split the omitted series by sign
   and sum each part. A drive lies in [0,1] so these sums bound every
   discarded contribution. Keep only taps that always sample after
   the earliest retained bit's ramp has settled for the all-history
   calculation. Older bits then cannot affect any retained tap.
2. At sample t, write Fᵢ for one lane's ramp step response at
   `t-i-shift[clock,i]`, including its fixed skew. With bits bᵢ the
   response is the sum of `(bᵢ − bᵢ₋₁) Fᵢ`. Regroup by bit. The
   coefficient of bᵢ is **Fᵢ − Fᵢ₊₁**. Fix two adjacent clock shifts
   and every lane's best bit is independent, subject to the requested
   target. Work backwards, storing the best suffix at each possible
   clock shift. At fixed numbers of shift choices, cost grows linearly
   in lane count. Distinct delays can increase the number of choices.
3. For a fixed word at t, a shift maximizes or minimizes the result at
   its endpoints or a step-response knot of any lane sharing that clock.
   Between sample phases where a knot enters or leaves a shift interval,
   each choice yields either an affine or constant response. A fixed
   sequence of choices and bits is therefore affine on the whole interval.
   Its extremes occur at the ends. Check these common phases across all
   clocks, even if their individual peaks prefer different times.
4. Recover both winning histories. Replay them from rest with **all**
   their echoes. These attained levels give the other side of each
   enclosure. The [independent check](check_eye.py) balances currents at
   both line ends, enumerates short words and launch schedules on a
   lattice containing every corner, and checks the timing traps above.

```sh
python3 tools/test.py lab/channel cli/line
```

## How close is a transient replay?

The [replay](../../bench/line/eye.py) generates six witness decks and
checks the voltage at the exact requested time against the rational
calculation. With the [reference tools](../../docs/references.md)
installed, run the two commands below. Omit `--refs` to check only Mirch.

```sh
python3 bench/line/eye.py --refs out/references/bin --step 1 --output out/eye-1.jsonl
python3 bench/line/eye.py --refs out/references/bin --step .5 --output out/eye-half.jsonl
```

The first command failed one of 18 checks in the initial run. On the
fast high witness, ngspice 47 with 1 ps maximum steps reported 1.469 mV
above the expected 258.008029 mV. Halving the step reduced that error
to 0.734 mV, inside the 1 mV reference replay budget. Xyce 7.10.0
with [tight timing matching](../../bench/line/README.md) at both step
limits and Mirch at its default settings agreed within 10 fV on all
six samples. Mirch used `line-pwl` on the public launch source, `5691704`. These
are individual witness checks. Even perfect agreement here would leave
the all-history search and the physical channel assumptions to verify.
