# Measurement and source regressions

Run from the project root with a C++20 compiler.

```sh
mkdir -p out
c++ -std=c++20 -O2 -Isrc src/meter.cpp src/source.cpp tests/meter/check.cpp -o out/meter-test
out/meter-test
```

The generic meter uses only accepted samples. Its memory grows with the number
of requests, independent of step count. It interprets the samples as joined by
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
Neumaier summation preserves 2 C in a synthetic cancellation case where
ordinary summation of the trapezoids would return zero.

The scheduler and evaluator compute the same rounded absolute pulse times.
The test walks a triangular wave for 10,000 cycles and jumps directly to
cycle 10¹² on a narrow-edge pulse. A nominal zero low interval within
two double-precision epsilons times the period is merged with the next cycle.
An unrepresentable rise or fall raises `E_TIME_RESOLUTION`.
