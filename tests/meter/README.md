# Measurement and source regressions

Run from the project root with a C++20 compiler.

```sh
mkdir -p out
c++ -std=c++20 -O2 -Isrc src/meter.cpp src/settling.cpp src/source.cpp tests/meter/check.cpp -o out/meter-test
out/meter-test
```

The generic meter consumes accepted steps. Its memory grows with the number
of requests, independent of step count. It ordinarily joins endpoints with
straight lines. An extremum or crossing inside an unsampled pulse can be missed.
Tighten the time step to check resolution.

A rise arrives from strictly below the level. A fall arrives from strictly
above. A touch counts, and a plateau counts once on arrival. Starting on a
threshold at time zero gives no initial event. Events are counted in a closed
window, including the exact left and right endpoints. The tests include a
zero-width window, an interpolated endpoint and a threshold plateau straddling
the left boundary.

A small numerical overshoot can look like an event. If a continuous
segment starts within four error scales of the level and lands within
one scale, the meter retains the candidate time until a later sample
clears one scale on the far side. A reversal or the end of the trace
before confirmation yields `uncertain_crossing`. A later event of the
same direction cannot restore the requested ordinal. Evidence can come
from outside the window. Explicit one-sided jumps have separate checks.

The scale uses the requested absolute tolerance (times 10⁻³ for current),
the relative tolerance times the level magnitude and a roundoff allowance
for subtracting the two terminals. Four scales is a screening heuristic.
It catches the [asymptote](../cases/README.md) without moving the
interpolation time of a resolved arrival. It can withhold a small true
contact and cannot bound the global error. Check tighter tolerances or
seek an independent physical limit for a close decision.

Integrals clip the first and last trapezoids to the requested interval.
For [unresolved jumps](../corner/README.md#clipped-windows) the meter uses
complete SDIRK stage means when available and withholds unsafe clipped values.
Neumaier summation preserves 2 C in a synthetic cancellation case where
ordinary summation of the trapezoids would return zero.

The scheduler and evaluator compute the same rounded absolute pulse times.
The test walks a triangular wave for 10,000 cycles and jumps directly to
cycle 10¹² on a narrow-edge pulse. A nominal zero low interval within
two double-precision epsilons times the period is merged with the next cycle.
An unrepresentable rise or fall raises `E_TIME_RESOLUTION`.

## When could a controller act?

The first input in [trip.mi](trip.mi) reaches 500 mV at 1 ns and holds there
until 2 ns. A separate ramp hits 750 mV at 1.5 ns. Which trip can the
sampled meter confirm by 2 ns?

```sh
out/mirch tests/meter/trip.mi
out/mirch tests/meter/trip.mi tail=490mV
out/mirch tests/meter/trip.mi horizon=2ns
```

In all three runs, the ramp crosses 750 mV three quarters of the way
through a 2 ns ramp. Its confirmation arrives at 2 ns. The first input
starts just 100 µV below its threshold, within the meter's screening
margin. Even though the nominal crossing is earlier, the meter has to
wait for more evidence.

| First input after 2 ns | `trip` | `delay` | `stats.confirmed_at.trip` |
|---|---|---|---|
| Rises to 510 mV | 1 ns | 0.5 ns | 3 ns |
| Falls to 490 mV | uncertain | uncertain | unavailable |
| Simulation stops | uncertain | uncertain | unavailable |

The first run retains the interpolation interval [0, 1 ns] in
`stats.sampling.trip`. The third sample after zero confirms the contact.
The elapsed time also needs that sample, even though its second edge was
confirmed earlier. The last two runs exit 1 with a successful solve.

A controller acting at 2 ns cannot use the first run's confirmed trip
to select the tail. It would be relying on the future it is about to
change. The confirmation time describes the meter on the accepted
samples. A finer grid can change it. Solving a shorter prefix can
also change the samples themselves. No online controller is simulated.
