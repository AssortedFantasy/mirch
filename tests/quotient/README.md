# How much of a transistor bank needs solving?

The `--fold` transient path first looks for [equal-voltage classes](coupled.md)
even with mutual capacitance and a finite supply. A current strike on one
of 4,096 coupled receivers leaves five unknowns. The next pass looks for
repeated components, including transistor chains. Both operate on explicit
decks and preserve each local voltage and the aggregate current at every
port. `.parallel` describes synchronized replicas compactly at input.
Run `python3 tests/quotient/check.py out/mirch` for regression checks.

## How the repeated-component pass works

Remove grounded independent voltage source nodes from the graph. Every device
joins **all** its remaining pins, including control and body terminals. Within
each connected component, number local nodes in declaration order. Equal
signatures require the same ordered devices, the same pins under this
numbering, the same external node IDs, and bitwise equal physical parameters,
source waveforms and initial conditions. The key comparison survives hash
collisions. Reordering declarations may forfeit a match.

Behind these prescribed voltages, each copy sees identical equations. Solve
one synchronized trajectory. Multiplying the entire static and charge stamps
by the copy count scales the internal KCL rows uniformly and sums every rail
current. This is implemented by scaling conductance, capacitance, current
amplitudes, diode IS, MOS KP and MOS gate capacitors. The source branches
themselves remain distinct. Equal drive voltages alone would be insufficient
to merge two rail current probes.

There is one further cut for operating-point initialization. Try nodes with
at least eight terminal incidences as ports even when their voltage is unknown.
Accept such a cut only for passive RC interiors with a resistive path from each
internal node to some port or ground. With port voltages fixed, interior G is
positive definite. Differences between two copies obey
`C z' + G z = 0` with zero initial difference and positive semidefinite C.
The stored difference energy cannot increase and G rules out hidden DC
freedom. The common driver still sees every load and solves for its voltage.

The numerical solve can change step counts, pivot choices or the DC branch
chosen in a multistable network. This method gives a synchronized solution.
It cannot certify uniqueness, stability to mismatch or behavior under
independent noise. Internal voltage sources, inductors,
voltage-controlled voltage sources and BSIM4 transistors remain explicit.
Use the unreduced solver for full traces.
See [the implementation](../../src/quotient.cpp) and [device scaling](../../src/multiplicity.hpp).

## Measured cold scripts

The fixture contains 1,024 explicit two-stage CMOS chains with 20 fF per stage,
1.8 V supply and synthetic level 1 models. One chain switches twice, the rest
have a grounded input. At revision `3259ff9`, `--fold` reduced 2,052 unknowns
to eight. All input generation and parsing still scale with the number of
explicit devices. For each setting, three interleaved fresh Python scripts
generated the deck, ran a fresh simulator and consumed the five measurements.
The clock includes process launch, output and shutdown. Filesystem caches
were warm. The unpinned CPU host was shared. Builds used the default Makefile
with GCC 13.3, Linux x86-64, Python 3 and one OpenMP thread.

For each engine the table gives its fastest tested setting passing **every**
budget and repetition. Step is in ps. Peak KiB is the largest child peak RSS
reported by Linux, which can include the inherited launcher footprint.

| Engine | Step | Relative tolerance | Median ms [range] | Worst budget fraction | Peak KiB |
|---|---:|---:|---:|---:|---:|
| Mirch --fold | 100 | 0.01 | 34.545 [33.258, 34.836] | 0.0377 | 19,712 |
| Mirch --generic | 100 | 0.01 | 488.104 [485.064, 494.040] | 0.0377 | 19,712 |
| ngspice 47 KLU | 1000 | 0.0003 | 158.054 [154.127, 160.460] | 0.648 | 25,276 |
| Xyce 7.10 serial | 1000 | 0.001 | 278.058 [270.972, 380.746] | 0.769 | 92,160 |

An independent two-state fixed-step RK4 at 50 fs predicts rising and falling
0.9 V crossings at 1.124073707 ns and 2.224073707 ns and supply charge
−73.53640102 fC. The 100 fs check agreed within 0.001 of each budget. Require
1 ps for each crossing, 1 mV for active and last output voltages at 1.8 ns,
and 1% for signed supply charge. External engines use IS of 1e−30 A and
GMIN of 1e−20 S to make additional junction leakage negligible at these biases.
No process card or extracted coupling is represented here. A subsequent
Xyce replay sets MINVAL to 1e−21 s for the two FIND samples to avoid
accepting an earlier time point as an exact match. All five reported
measurements at the winning Xyce setting were unchanged at output precision.

All 153 sparse runs returned measurements. Some settings missed accuracy,
including ngspice and Xyce at 100 ps and relative tolerance 0.01. Allowing
much larger steps with tighter tolerances cut the best competitor latency by
more than half. In a separate check with all 1,024 chains switching together,
all four passed at 10 ps and relative tolerance 0.001. Their medians in table
order were 36.590, 1884.752, 374.444 and 734.381 ms. Distinct waveforms or
independent mismatch would erode the benefit. Even a single coupling capacitor
can merge components and prevent the fold.

## When input generation dominates

Replacing the quiet chains with one explicit `.parallel` declaration removes
the linear deck cost. A **billion** two-stage chains, one active, took 35.627 ms
median [35.468, 37.246] with eight unknowns and 2,764 accepted steps. This
is a compressed mathematical input with identical ideal replicas. It makes
no claim about a billion independently addressable cells.

All billion switching together exposed a limit. At 10 ps maximum step,
relative tolerance 0.0001 and default absolute tolerance 1e−8, three attempts
hit the million-step limit near 1.025 ns. Changing the explicit absolute
tolerance to 1e−6 gave 42.457 ms [41.646, 43.261] with six unknowns, 6,313
accepted and 84 rejected steps. The worst error consumed 0.000408 of its
budget. The two runs have different absolute tolerances. Large multiplicity
amplifies roundoff in total-current equations. A separate earlier failure at
1,024 copies was resolved by pivoting on forced voltages before checking the
componentwise residual.

## Replay

Use [race.py](race.py) from the repository root. Supply a directory containing
`ngspice-47` and `Xyce-7.10.0`. Each JSON report contains individual timings,
settings, executable and deck hashes, memory, results, errors and failures.
The `settings` array records disqualifying errors and failures. The `best`
object and terminal timings admit only settings with every measurement in
every repetition within budget. If any engine has no qualifying setting
the command exits nonzero. These grids searched the
settings shown above. Use `--revision` to identify a binary built separately.

```sh
python3 tests/quotient/race.py --count 1024 --refs "$REFS" --settings 10,1e-4 10,1e-3 20,1e-3 30,1e-3 100,1e-2 --report out/sparse.json
python3 tests/quotient/race.py --count 1024 --refs "$REFS" --engines ngspice xyce --settings 12,1e-3 15,1e-3 17,1e-3 20,5e-4 30,1e-4 50,1e-4 100,1e-4 300,1e-4 --report out/tuned.json
python3 tests/quotient/race.py --count 1024 --refs "$REFS" --engines fold ngspice xyce --settings 1000,1e-4 1000,3e-4 1000,5e-4 1000,1e-3 1000,3e-3 --report out/free.json
python3 tests/quotient/race.py --count 1024 --refs "$REFS" --activity all --settings 10,1e-3 --report out/dense.json
python3 tests/quotient/race.py --count 1000000000 --engines replicas --report out/quiet.json
python3 tests/quotient/race.py --count 1000000000 --engines replicas --activity all --atol 1e-6 --report out/loud.json
```
