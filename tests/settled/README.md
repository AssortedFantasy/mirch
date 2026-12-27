# When is a signal ready to use?

A detector must stay above 500 mV through a capture at 7 ns.
A [neighboring pulse](../../bench/session/which_transition.md#what-if-the-false-pulse-comes-after-launch)
lasts long enough to cause a false transition **after** the launch.
An engineer choosing the smaller delay gets opposite answers depending
on which transition counts.

```sh
for path in 1.2kOhm 5kOhm
do
    out/mirch run bench/session/after_launch.mi leak.value="$path" \
      --ask 'ready = settled(run.v(out), lower=500mV, from=5.1ns)' \
      --ask 'latency = elapsed(launch, ready)'
done
```

| Neighbor path | First rise | Settled through 7 ns | Latency from launch |
|---|---:|---:|---:|
| 1.2 kΩ | 5.65186 ns | 6.15403 ns | 1.05599 ns |
| 5 kΩ | 6.06193 ns | 6.06193 ns | 0.96389 ns |

The 5 kΩ path is ready about 92 ps earlier. The [independent RC calculation](../../bench/session/which_transition.md)
integrates each input ramp analytically. The [script](check.py) checks
the ordering, times and repeated edits against that calculation.

## One window, one answer

`settled(signal, lower=..., upper=..., from=..., to=...)` and
`.measure ready v(out) settled lower=.5 upper=1.1 from=5.1n to=7n`
ask for the earliest start of an in-band interval lasting through `to`.
Use either bound or both. Omit `from` for zero or `to` for the
simulation stop. A later stop can change the answer when `to` is omitted.
Use a positive duration and distinct bounds. Voltage differences and
signed branch currents work too. For example, `settled(run.i(drive),
lower=-1mA, upper=0.1mA)` includes 0 A in the allowed range.

- `ok` reports seconds from the start of simulation. The answer equals
  `from` when the whole window is valid. A resolved jump into the band
  counts at its timestamp. A jump out at `to` belongs to the next interval.
- `not_settled` means the signal was clearly out of bounds at `to`.
- `uncertain_settling` means Mirch could not resolve the answer.
  Both bounds are inclusive, but equality at the end of a window,
  grazing a bound or a threshold plateau can leave too little numerical
  evidence. A crossing exactly on a sample can be confirmed by a later
  sample clearly inside. A marginal visit after confirmation could
  change the time, even if the signal never clearly leaves the band.

Both missing statuses omit the numeric value. They propagate to an
`elapsed` measurement. Other observations remain available. A failed
solve has its own status.

## How strong is the evidence?

The [sampled method](../../src/settling.cpp) retains one candidate per
question. A straight segment stays in a closed band if both endpoints
do. Each clear violation discards the previous candidate and any
ambiguity about earlier contacts. For a voltage limit L the margin
uses `atol + rtol × abs(L)` and an allowance for roundoff in the
probe difference. The absolute current term is `atol × 0.001`.
These are practical contact checks. Narrow dips **between** the
accepted samples can still go undetected. Refine maximum step and
tolerances independently before relying on a close decision.

In JSON, `stats.sampling.ready` locates the entry bracket.
`stats.confirmed_at.ready` gives the accepted sample needed to finish
the window. This can be later than the requested end when the window
clips a segment. Changing a question can change dispatch and the time
grid. A settling question uses the sampled solver unless a method can
check the whole interval. `--race` requires a separate request.

[The meter check](check.cpp) uses bisection over all suffix extrema
of 2,048 generated piecewise-linear trajectories. It also tests
common-mode cancellation, directional entry, touches and unresolved
jumps. [The CLI check](check.py) adds a real line delay, a capacitor
current jump, component edits, independent domains and malformed inputs.
