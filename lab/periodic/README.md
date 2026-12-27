# A billion PWM cycles, 153 cycles of peak searches

[Power conversion trial](../../docs/research/power.md) · Python 3.10 or newer,
standard library. This standalone experiment solves the **ideal**, fixed-duty
buck with an underdamped LC filter and a piecewise constant resistive load.
It has its own interface and no dependency on Mirch's netlist parser.

```sh
python3 lab/periodic/buck.py --cycles 1000000000 --initial 1.7 4.78 \
  --edit 2000,801e-9,1.2 --edit 3000,801e-9,2.4
python3 lab/periodic/check.py
python3 lab/periodic/bench.py > /tmp/periodic.json
```

The source switches from 12 V to 0 V at 800 ns in every 2 µs cycle.
L = 10 µH, C = 22 µF, initial R = 2.4 Ω. The initial pair is in amperes
and volts. Omit it to start on the exact periodic orbit. Each ordered edit
replaces R at a zero-based cycle and a local offset strictly inside that cycle
in seconds. This preserves the 1 ns spacing after the falling edge even late
in a long run. Multiple edits per cycle are supported. The Python API also
accepts a `Buck` with different circuit values.

JSON reports the final state, global voltage extremes, maximum inductor
current and largest peak-to-peak voltage **within a single cycle**. Each
uninterrupted span of whole cycles reports the first cycle starting a run
of twenty means within 1% of duty times input. A null `recovered` indicates
no such run before the span ends. Edit cycles contribute to extrema and are
excluded from the recovery test. Invalid and unsupported inputs fail the run.

## Why the skip preserves extrema

Let `a = 1/(2RC)`, `w = sqrt(1/(LC) - a²)` and `z = v + j(i/C - av)/w`.
At constant drive u, `z - u(1 + ja/w)` evolves by multiplication with
`exp((-a - jw)t)`. Compose the two switch phases and solve the scalar
complex affine fixed-point equation for the periodic state. Compute the
state after N cycles by rotating and damping the displacement from the
fixed point for NT seconds. A load edit preserves i and v, changes coordinates
and restarts the argument.

For **every** phase s of cycle n, the voltage and current are affine functions
of the same two coordinates

```text
p[n] = exp(-a nT) (cos(nwT), sin(nwT)).
```

So is the difference in voltage at any pair of phases. If a later p lies
inside the convex hull of an earlier prefix, *none* of those quantities
can exceed its range over the prefix. Maximizing over all pairs of phases
then gives a bound on worst cycle ripple. This argument allows peak times to
move between cycles.

Take θ as the unsigned rotation per cycle folded into [0, π]. For 0 < θ < π,
the first `m = floor(2π/θ) + 2` directions cover the circle with gaps at
most θ. In every unit direction the largest projection of these points is
at least `exp(-a(m−1)T) cos(θ/2)`. Their convex hull therefore contains the
centered disk of that radius. Once the rotating point enters that disk its
radius keeps decreasing. The solver rounds the radius down slightly and
resolves an extra cycle. This bound is independent of the initial state,
probe phase and number of subsequent cycles.

Inside a constant-drive interval each derivative is a damped sinusoid.
Evaluate the endpoints and the first two stationary points, if present.
Later peaks of either sign are closer to equilibrium. Recovery requires a
separate check of consecutive means. Obtain each from inductor volt-second
balance, `mean(v) = duty × high − L Δi/T`, using one complex multiplication
per cycle until the criterion holds. The peak bound alone says nothing
about when a threshold is first crossed.

## Evidence

For the command above, 153 resolved cycles (including two edits) and
323 mean checks give 3.871238206–5.902505400 V, 172.345580 mV maximum
cycle ripple and 5.084940359 A peak. The load changes recover at cycles
2088 and 3177. Moving both edits a billion cycles later preserves those
measurements and shifts the two recovery indices by exactly a billion.
Starting on the periodic orbit reduces the peak search to 104 cycles.

- Against a separate event-aligned RK4 integration over 5,000 cycles, the
  minimum voltage discrepancy fell from 8.92 µV at 40 subdivisions per
  cycle to 0.169 µV at 160. Both runs matched the recovery indices.
- Sampling the periodic solution at switching edges sees **39.70 µV**
  of ripple. Its continuous peak-to-peak value is **6.548431 mV**.
- `check.py` also compares the shortcut to every-cycle evaluation with
  arbitrary initial states, folded phase advances, coincident switches and
  short spans with missing recovery.

Fresh CLI latency on Linux x86-64 with CPython 3.12.3 and solver revision
`c08d588`. Entries are median [min, max] in ms for five runs per method.
The driver alternates method order, timing argument construction through
subprocess shutdown and JSON consumption. It checks all answers against the
5,000-cycle direct result with a 1e−10 absolute budget in volts and amperes
and exact recovery indices. The remaining transient on this case has decayed
below that budget. Peak child RSS across all runs was 18.5 MiB.

| Cycles | Hull prefix | Every analytical cycle (`--direct`) |
| ---: | ---: | ---: |
| 5,000 | 23.69 [23.24, 25.07] | 39.96 [38.63, 40.79] |
| 100,000 | 24.23 [23.23, 25.07] | 314.94 [309.46, 333.67] |
| 1,000,000,000 | 23.13 [23.06, 23.94] | unmeasured |

Both paths share the phase formulas and recovery loop. The comparison
isolates cycle elimination in this prototype. No general SPICE engine was
timed. Python startup dominates short runs.

## Limits and next attack

The proof assumes fixed switching phases and a single damped pole pair.
Binary64 implementation errors are tested empirically, without interval
certification. Near zero or π folded phase the code falls back to visiting
every cycle. Extremely high Q, nearly critical damping and near-aliasing
can make the bound expensive or poorly conditioned. The shortcut rejects
a search exceeding a million cycles per span. The physically different
MOS converter with feedback, dead time and losses remains open.

A useful extension is a switched system with more state. For any repeating
affine map, finding one new state inside the convex hull of the previous
states makes that hull invariant under the map. Try a checked membership
test on a four-state filter, with a fallback when the transient approaches
the periodic state from just one side and containment never occurs.
