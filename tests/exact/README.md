# RC fanout without time stepping

For a transient measurement with constant excitations, [the analytic
solver](../../src/exact.cpp) can remove the time grid. Each voltage source
must connect a distinct node to ground. Every other node needs at least one
resistor to a fixed voltage, with all its capacitors to ground. Independent DC
current sources can join any nodes. Parallel capacitors must have compatible
initial voltages under `init=given`.

Writing the total conductance as G and the total drive current as B gives
`C dv/dt = B − G v`. Each node is either constant or has one exponential
with time constant C/G and asymptote B/G. Store the asymptote relative to
the rail connected by the smallest resistance. With 1 V across 10⁻²⁰ Ω and
1 Ω in series, two rounded 1 V readings would suggest zero current. The
stored drop across the first resistor recovers the correct 1 A.

We sum the connected branch currents once per supply, coalescing equal time
constants. A node probe takes constant work. An arbitrary rail-current
sample or integral costs one evaluation per distinct nonzero term. Peak
and crossing queries work for any monotone sum with same-sign coefficients.
For two opposing terms, the zero of the derivative gives the only possible
turning point. Search just the arc of the requested direction. Single-mode
crossings use a logarithm. For mixed sums, sort derivative terms by
increasing decay rate. If all coefficient prefix sums have the same sign,
summation by parts establishes monotonicity. Otherwise search for turning
points with [modal isolation](../modal/README.md). Failure to resolve a
mixed sum yields `uncertain_crossing` or `uncertain_extremum` on that query.
An extra probe must never turn an exact missing event into an apparent hit
on a sampled trace. Coupled nodes and time-dependent sources
pass to the next solver. `--generic` or a trace bypasses this method.

These equations are analytic. They still incur floating-point error, including
loss of significance near cancelled sums and nearly tangent crossings.
`maxstep` controls numerical integration and has no effect here.

## Check and scale

From the repository root, after building Mirch, run

```sh
c++ -std=c++20 -O3 -Isrc tests/exact/check.cpp src/exact.cpp src/meter.cpp src/settling.cpp src/modes.cpp -o out/check-exact
out/check-exact
python3 tests/exact/fanout.py out/mirch 1000000
```

The generated flat deck has 1 kΩ per branch, one 1 pF capacitor among
999,999 loads of 1 nF each, and a one-second horizon spanning one billion
fast time constants. Only the requested five quantities are checked. They
are both half-rise times, the peak voltage difference, signed supply current
at 1 µs and integrated supply current. The script fails if any relative error
exceeds 10⁻¹², if the analytic path was skipped, or if any steps were taken.

One Linux x86-64 run at revision `39ec15d`, GCC 13.3 with default Makefile
flags, used zero steps. The peak difference was 0.9921160721936046 V.
Generation took 0.248 s. Total from generation through process exit and JSON
decoding took 2.377 s with a child peak RSS of 1,078,196 KiB. The timer
excludes Python startup, reference checks and hashing. This is one scale
probe without cache controls or competing timings. Input reading, name
resolution and state construction still grow with the explicit circuit.
A compact array representation could attack that remaining cost.

The input SHA-256 was
`e5ca017c312b8e431cd3df38c6770b7c8fa3a98dfe454b04cc1034d942858ef5`.
The binary SHA-256 was
`4a2a7655fd63dbd6fc5f84800a2915f69045f72958083e7e0b05eb81f9b8ef24`.

## Cancellation in large fanouts

A small branch can disappear when currents of opposite sign flow
through a clamp. [The settling tests](../settled/README.md#how-big-was-each-contribution-before-subtraction)
exercise the same cancellation in nodal injections and repeated poles.
Mirch keeps extra terms for compensated sums and the magnitude of the
individual contributions. It allocates the per-node correction array
only if there is a nonzero injection relative to the local reference
rail. It assembles current waveforms only when a current was requested.

A single voltage source driving discharged passive loads has like-signed
current contributions, including their decaying coefficients. Those
current sums can skip compensation unless the request includes a current
settling band. A settling check always needs the original magnitudes.
Asking for the extra check can change the final rounded digits.
