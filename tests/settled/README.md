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

## How close to the final voltage?

A single DC-driven RC pole is monotone. A clear violation followed by
an in-band final value establishes a unique entry. For a rising charge
from zero to V through a time constant τ, that time is τ ln(V/(V−L))
at the lower limit L. The same logarithm works for a falling response
using the upper limit and the initial distance to the asymptote.

In Zepto Z4-03, V = 1 MV, L = 999999.9 V and τ = 1 ns. The
[CLI check](check.py) gives 16.118095651 ns for the parsed inputs.
At `d643c49` a local voltage check around entry returned
`uncertain_settling` because the remaining slope was too small.
The one-pole method now checks the full window and its end against
the original roundoff margin before accepting an analytic entry.
An unresolved final contact still gives `uncertain_settling`.
Multi-pole and periodic signals retain the local checks below.

## Which of a billion cycles was the last to overshoot?

[This RC startup](startup.cir) has a 1 s time constant and a 100 MHz
drive. It starts at 800 mV and approaches a ripple around 500 mV. When
does it enter **and stay in** 490–510 mV through the end of the run?

```sh
out/mirch tests/settled/startup.cir
python3 tests/settled/startup.py
python3 tests/settled/reflections.py out/mirch
```

The last offending peak is in cycle **340,119,750**, about 20 pV above
the upper limit. Mirch returned 3.4011974956900248 s using `pulse-rc`
with zero time steps. The [independent calculation](startup.py) gives
3.401197495690024873 s for the same binary64 inputs. It integrates
each ramp in 65-digit decimal arithmetic. On the falling ramp, check
the instant the input passes 510 mV. If the capacitor is above the
limit then, it must still come down. Otherwise it cannot cross upward
again that cycle. The excess over the periodic response at this phase
decays geometrically, so a logarithm selects the last cycle directly.
We solve for the final entry only on that cycle. Raising the bound by
roughly 20 pV puts this peak so close to the limit that Mirch reports
`uncertain_settling`. The nominal precision assumes exact circuit
parameters. Component uncertainty can move the answer by many cycles.

Mirch takes a different route. As the start of a suffix moves later,
its minimum can only increase and its maximum can only decrease.
[Search the ordered timestamps](../../src/settling.cpp) for the first
suffix passing both limits. At most 63 bisections suffice for binary64
times. Each probe asks the existing RC or reflected-line method for
extrema over the remaining interval. A clear violation just before
entry and a clear suffix just after it must survive a roundoff margin
of 256 machine epsilons times a waveform scale. This checks sensitivity
to nearby contacts without providing a rigorous error bound.
Analytical answers have no sample bracket or confirmation sample.

[The reflection check](reflections.py) varies termination, delay, probe
and capture window across 160 circuits. On this revision 54 used
`line-periodic`, 11 used `line-bounded` and 95 fell back to direct
propagation. All statuses agreed with direct event replay and the
largest time difference was 1.06e-22 s. The fallback cases check
dispatch only. Replay uses the same device laws and checks how the
waveform was reduced.

## How big was each contribution before subtraction?

Three currents of +1 A, +1e-20 A and −1 A leave a residual of +1e-20 A.
Ordinary accumulation can erase the middle branch, making a clamp look
quiet inside a ±1e-21 A band. The [regression](check.py) varies the
device order, then repeats the experiment with a resistor and three
decaying RC loads. The DC-driven RC method keeps compensated sums of
drives, endpoint currents and equal-pole coefficients. For all three
experiments the reported residual agrees with the direct calculation.
The settling check still reports `uncertain_settling` because the band
is far smaller than the roundoff margin on the original contributions.

The same caution applies to a pair of pulse-driven loads. Tiny differences
can disappear when forming initial offsets from a shared rail. The
settling check considers each branch before subtraction. It can decline
a true match, including when symmetry would prove the difference is zero.
