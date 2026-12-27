# Finding the billionth crossing

For a grounded PULSE source feeding parallel resistive and RC loads,
[the analytic solver](../../src/rc_pulse.cpp) can jump to a requested
cycle. Each load may include a divider to ground, multiple resistors to
either rail and parallel grounded capacitors. Run from the repository root.

```sh
make out/mirch out/check-pulse
out/mirch tests/pulse/billion.cir
out/check-pulse
python3 tests/pulse/check.py out/mirch
```

The fixture spans a billion periods of 10 ns. Each half-cycle has a 1 ns
ramp and a 4 ns hold. The time constant is 1 ns. Symmetry fixes the
limiting load voltage at each rising command by requiring the voltage
five time constants later to be its complement. The check derives the
first crossing from startup and the billionth from that independent
limiting state. The latter differs from the exact initial-state solution
by a factor proportional to exp(−10¹⁰). It also tests charge, both extrema,
closed window boundaries, absent events and a different initial condition.

## How it skips work

The cycle map has slope exp(−period/RC). After computing its fixed point,
the state at any cycle follows from one exponential. A probe at any fixed
phase is affine in that state and therefore monotone across cycles. Only
the first and last complete cycles and the partial boundary cycles can
determine an extremum. Integrated current follows from the capacitor
charge change. Integrating KCL yields the output voltage integral.

Inside a ramp, any voltage or source current is affine in time plus one
decaying exponential. The derivative can change sign once. For a rising
edge, intersect the two conditions that the rising arc starts below the
threshold and finishes at or above it. Each endpoint value is either a
phase boundary or a phase extremum, monotone over cycles in either case.
Binary searches give the interval of qualifying cycles for each phase.
Rank the events by adding interval counts, then solve a single local
crossing. Falling probes use the same search after sign reversal.
The cost is logarithmic in the cycle count for edges and constant for
samples, extrema and integrals.

## Keeping an observation stable under added loads

[The rail tests](check.py) append a shunt and a second capacitor with a
different time constant. They require identical measurements on the first
branch, including crossing times. The source is ideal, so its current
must change. The tests check charge, extrema, edge times, reversed polarity
and differential probes against independent formulas. They limit a generic
transient to 32 accepted steps to expose accidental changes of solver.

With drive u and one filtered copy x per time constant, write the signal as

    D u + sum_i w_i (x_i - u) + sum_i B_i exp(-t/tau_i)

where tau_i dx_i/dt = u - x_i, x_i(0) = u(0) and B_i accounts for stored
charge at startup. For a divider with drive conductance g, ground
conductance h and capacitor C, the terminal voltage is g x/(g+h) at
ordinary startup. The source current is −g h u/(g+h) + g² (x-u)/(g+h).
This avoids cancellation in the source current of a nearly settled load.
Equal poles combine. A difference of identical filters can leave just
one decaying voltage with no finite zero crossing.

[Current ranking](../../src/pulse_load.cpp) exploits passivity. On the
up-ramp, x-u starts nonnegative and has a negative derivative that
decays exponentially. On the high hold, x-u is negative and increases.
The signs reverse on the other two phases. All load currents have the
same direction of change within each phase. If their periodic startup
corrections also share a sign, two monotone tests at each phase boundary
rank the summed current in O(m log N) work over N periods and m distinct
poles. Under ordinary DC startup both conditions hold automatically.
Samples, areas and extrema need O(m) work. Extra loads add no per-query
work to a voltage measured on an existing branch.

Opposing differential signals and incompatible startup corrections may
break these monotonicity conditions. Their extrema and edges use
[periodic spectrum search](../../src/extraction/periodic.hpp), reported
as `pulse-rc-spectrum`. It bounds the variation over blocks of cycles
and can return an uncertain measurement. Other measurements retain their
own answers.

The solver uses nominal phase durations in extended precision and returns
double timestamps. The generic path rounds each separate absolute breakpoint.
The analytic path declines unresolved phase durations and excessive estimated
input error from breakpoint rounding. Very narrow windows, near-tangencies
and cancelled integrals can lose accuracy. This method assumes fixed R and C
and a prescribed drive. A coupled load needs a different solver.
