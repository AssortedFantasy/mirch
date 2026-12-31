# AC response and a 100,000-section ladder

Run `python3 tests/ac/check.py` from the repository root after building
`out/mirch`. It checks a 10,000-Q resonator, feedback gain, source polarity,
a biased MOS stage against a centered DC slope, a loaded ladder and a
shuffled tree with a cycle added. It also exercises coupled buses,
current injection and differential probes across near shorts.

## Generic and tree methods

The generic solver forms the derivatives of current and charge at a DC
operating point and solves `(G + jωC)x = b` with adjacent real and
imaginary unknowns. Linear circuits with zero DC drive admit a zero bias.
For [passive linear networks](#when-dc-has-many-solutions), even nonzero
drive can skip DC factorization. Drive amplitudes are real and all
reported phases use the positive-frequency convention.
The phase of a computed zero has status `undefined_phase`. On small
passive RC meshes Mirch rechecks tiny voltage signals using the original
component values. Larger or active bridges can still gain a spurious phase
or lose a real signal near balance. See the [limits and replay](../../bench/ac/null.md).

The tree path handles one grounded ideal voltage source
with zero DC drive, positive R and C, arbitrary shunts to ground and a tree
of inter-node branches. Let a leaf have total shunt admittance Y and let
the edge to its parent have admittance g. Remove the leaf, add gY/(g+Y)
to its parent, and store g/(g+Y). This avoids cancellation in
`g - g²/(g+Y)`. At the root the input current is known. A reverse pass
multiplies each parent voltage by the stored factor to recover its children.
A third pass checks both real and imaginary KCL at every original node with
a componentwise backward error limit of 1e-10. A cycle can still use the
mesh method. Otherwise a failed tree check returns to the generic method.
Use `--generic` to force that method. The tree method takes linear time and space.

With 1 V across 10⁻¹⁶ Ω and 1 Ω in series, rounded node voltages can lose
the entire current. The tree recursion retains the branch current and
computes drops on adjacent nodes directly from the loaded admittance.
Both methods recover 1 A and 10⁻¹⁶ V in this example. Nonadjacent tree
probes can still lose very small differences.

In a weakly grounded group the generic solver uses one common voltage
and local differences. Its common equation sums the original current
balances before elimination. When refining it, cancel internal stamps by
column before multiplying by voltage. Parallel current sources are combined
as a sum of non-overlapping terms before separating drives below √ε times
the peak current for a second solve with the same factor. Splitting earlier
lost a 100 mV signal in the [parallel source test](check.py). Two large
sources leave 2⁻⁵³ A, a third cancels it and the last injects 10⁻³³ A into
10³² Ω. This numerical stress test assumes ideal current sources.
If a passive RC solve fails the local current check, a graph traversal
can prove that an undriven limb connects at only one voltage. The solver
copies that voltage to the limb and checks the original equations again.
The [reciprocity experiment](../../bench/gradients/README.md#does-swapping-the-drive-and-probe-change-the-answer)
exercises both the common voltage and the differences.

## When DC has many solutions

A 1 V AC source across 1 µH sets the current phasor to
`1/(jωL) = −15.9154943091895j mA` at 10 MHz. The DC current is free.
At `9cc8025` an unrelated 1 µV source changed this answer to
`E_SINGULAR`. The [AC check](check.py) now recovers the same phasor at
both offsets and retains the marginal zero mode. Moving that 1 µV
across the winding instead forces a current ramp, so AC must fail.

With positive resistors, fixed L and C, mutual K and independent sources,
first check that every V–L loop has zero total DC voltage. Contract the
V–L edges, keeping the fixed voltage differences. The remaining resistor
network has one free voltage shift per floating component. Its current
equations have a solution exactly when the prescribed DC currents into
each component balance. Both checks sum the parsed binary64 values
exactly. The AC matrix is independent of the free DC quantities.

These checks also apply to ports, thermal noise, loop gain and AC
component derivatives. A nonlinear capacitance or resistor flicker law
can require actual bias values. Changing a DC drive can break consistency,
so checked DC source derivatives require a bias solve. With nonzero DC
drive, circuits containing controlled sources or distributed models also
retain the general solve. The finite-frequency equations and the separate
DC return-ratio test in `stb` can still be singular.

## When does rounding one resistor halve the answer?

```spice
I0 0 out AC 1e-17
R1 out 0 .9999999999999999
Gneg 0 out out 0 1
.ac freq=1k
.measure answer v(out) real
```

The source cancels almost all of the resistor's conductance. On the parsed
inputs the voltage is `I R / (1 − R)`, **90.071993 mV**. Rounding `1/R`
first doubled the net conductance and gave 45.035996 mV. Even a perfect
solve of that rounded matrix would give the wrong decision at 70 mV.

For rows with opposing signs, generic AC keeps the remainder of the
reciprocal `g = 1/R` as another branch contribution, `fma(-g,R,1)/R`.
It survives until the solver combines entries at the same row and column.
The [AC checks](check.py) use exact fractions of the parsed values and
add a shunt capacitor. The [adjoint check](../gradients/ac.py) puts the
pair between two non-ground nodes and checks both voltage and slope.
A unity follower in the feedback path moves the opposing term into another
column. A 0 V ammeter in series with the resistor moves it to another row.
The solver can express equal voltages with one common voltage and a
difference, retaining the original branch equations. It checks the signed
sum of terminal currents in choosing that coordinate. At a resistance of
0.9999999999999 Ω and 10 fA drive, the follower gave 99.858085 mV with a
reported backward error of zero. It now gives the expected 99.968915 mV.

A scaled follower can still defeat the factorization. Replace the feedback
with `Ecopy y 0 out 0 .5` and `Gneg 0 out y 0 2`. The balance check can
combine terms related by exact powers of two and refine the 10 fA case.
At the smaller gap in the deck above the pivot check still reports
`E_SINGULAR`. Other gains can lose precision without a diagnostic.
These numerical checks assume exact component values.

## Coupled RC networks

The [mesh solver](../../src/ac_mesh.cpp) accepts passive networks with
distinct grounded voltage sources and zero DC drive. Alternatively use
one grounded AC current source with optional zero-volt ammeters to ground.
A single voltage source driving a tree still gets the tree method above.
Look for `stats.method=ac-mesh` in the response.

The solver removes a free node in order of fewest remaining neighbors.
If the node has branches of admittance `y[j]` and `S = sum(y)`, add
`y[j] y[k] / S` between each pair of its neighbors. Ground is a neighbor
too. A current injection `I` passes `I y[j] / S` to neighbor j. This
is exact elimination in complex arithmetic. Each frequency reuses the
order and edge indices in a [fixed binding](../../docs/stream.md#sweep-a-frequency).
All admittances and drops are computed anew.

To measure a voltage difference, include a zero-admittance branch in
the graph. In reverse order recover each branch drop from known drops
between the remaining neighbors,

```text
V[i] - V[j] = (I + sum_k y[k] (V[k] - V[j])) / S
```

This retains a 10⁻²⁰ V difference between two nodes which both round to
1 V in the [contact test](check.py). Source currents use compensated
sums over original devices, including parallel branches. The solver checks
node current balance using those original connections and the reduced
boundary currents. It checks voltage consistency on every edge including
fill. Both checks use a relative tolerance of 10⁻¹⁰ on sums of complex
one-norms. As with the tree check, a small residual gives no guarantee of
relative accuracy on a nearly cancelled measurement.

The generic method takes over on unsupported inputs, extreme admittance
ranges, failed checks and large fill. A star may have at most 128 live
neighbors besides ground. The schedule may store up to 64 pairs per
initial edge slot on average, including one ground slot per node, and
at most 2²⁴ pairs in total. A differential probe can change the order
or tip a graph over one of those limits. Compare an
[eight-wire bus](../../bench/ac/README.md#coupled-wires) with a bridge
added and removed.

## Weak returns and near shorts

A zero-volt current sensor can bridge an idle RC loop. If the loop
has just one connection to the rest of the circuit, all its nodes
follow that terminal and the sensor carries no AC current. A rounded
voltage difference can still make the relative current error one.
Mirch tests that equality against every original equation. The
[bridge checks](check.py) also attach a 1 TΩ load or a 1 pA source
to verify that a small physical current survives.

At −40 °C a pair of diodes behind 209 mΩ contacts can present a very
high impedance. Adding each diode's small-signal conductance to the
contact's diagonal can round away the entire return. At 10⁻¹⁷ A bias
and 10⁻²² A AC drive, the ordinary assembled matrix gave −9.69 × 10²⁶ V
with a small backward error. The expected bus voltage is 200.087 nV.
The [independent comparison](../../bench/verify/sharing.md) also checks
asymmetric contacts and a sensor with 100 GΩ bias and a 1 pF shunt.

Low-resistance contacts can also lose the DC drop **before**
linearization. With 1 pA of bias the same pair needs 10 aV across a
20 µΩ contact. If ordinary Newton updates stall, the solver can
[retain wider DC voltages](../../docs/history/dc.md#small-voltage-drops-on-high-rails).
The small-signal stamp is then evaluated at that bias. For a thermal
diode the electrical terminals use the refined difference and the
private thermal node keeps its own temperature rise. At 1 kHz, 1 fA
of AC drive gives about 20.0913 µV. The test shifts the return to 10 V
and separately checks contacts down to 200 fΩ.

Generic AC and linear harmonic balance use the same
[frequency-component solve](../../src/ac_linear.cpp). For each group
connected by R, V and L, the solver compares the response to a common
voltage with the sum of the absolute admittances. It stops groups at
fixed references and at resistors no stronger than a direct resistive
return. If the ratio is below the square root of machine epsilon,
one unknown becomes the common voltage and the others become voltage
differences. The common column is the sum of the original device
derivatives before duplicate entries are combined. This coordinate
change preserves every branch and both frequency components. On a
failed non-DC solve the same screen can also group nodes across coupling
capacitors. Mirch retries only if this selects a different basis. The
check includes a 10 µF coupling capacitor with a 10⁻²¹ F shunt and
the corresponding floating circuit with the return removed.

A second check evaluates the original device stamps, including
linearized nonlinear and private equations. In a nodal row it subtracts
nearby voltages before multiplication and accumulates the coefficient
of the common voltage with compensation. It compares the combined
absolute real and imaginary residual against 10⁻¹⁰ of the summed
magnitudes in these coordinates, with no fixed current floor. It
reuses the factors for up to four corrections and keeps the low parts
of restored voltages for differential probes. A failed check gives
`E_RESIDUAL`. This local test gives no global forward-error guarantee,
especially near a pole or when the DC bias is itself inaccurate.

### Equal responses under load

At `9b484b9` the Yocto common-mode probe, three-pole loop and isolator
(cases 16, 30 and 31) all exposed a relative residual of order one.
Two active arms can have exactly equal outputs. A difference in their
low words creates a spurious current into the common-mode sense node.
An unloaded follower at DC can likewise have a spurious branch current
of 10⁻⁴⁰ A. Adding a current floor would also hide a real weak response.

After four failed corrections the solver can propose equalities between
matching rounded phasors and omit exact zeros. Write the proposed solution
as `x = Ty`, with one independent coordinate per group and component.
For nonsingular `A` and `m` columns of `T`, `AT` has rank `m`. If
`[AT,b]` has only `m` distinct nonzero rows, its rank is also `m`, so
`ATy = b` is consistent. Mirch compares signed counts of identical raw
stamps, keeping the drive in the comparison. If an undriven equation
under the proposed ties has only one term, also propose its unknown
as zero **before** counting rows and columns. The solver rechecks
every original equation at the unchanged tolerance.

At `d643c49` two half-gain stages in a common-mode feedback path
left `v − v/2 = w` and `v/2 = w` as separate rows. The DC check gave
`E_RESIDUAL` with a 4 kΩ bridge between the two 1 kΩ arms. Combining
coefficients only when every operation is exact, and comparing rows
up to sign, proves the shared constraint. The [loop tests](../stb/check.py)
now give DC return ratios 0.5 in common mode and 20/1.5 in differential
mode. They also check a 3.5× ideal voltage amplifier driving a Wien
bridge. The [dense retry](../linear/README.md) recovers the ideal
159.154943 Hz crossover and −1.338936 dB gain margin in both probe
orientations. A 1 Ω series resistor moves the crossover to 159.075425 Hz.

Yocto V8-05 exposed the importance of this order at `9cc8025`. For
two matched stages with a 500 Ω bridge between feedback inputs,
equal series drives imply zero bridge and probe currents. Retaining
the two probe current symbols made identical output equations look
different. Both AC paths and common-mode STB reported `E_RESIDUAL`.
Run `python3 tools/test.py cli/ac cli/stb` to check the repair. At 1 Hz
the 1 V drives now give 0.666665204507862 V output magnitude. The
common-mode return ratio is 2 mS divided by the load admittance
(1 mS + jω × 1 µF), giving 120° phase margin at 275.664447711 Hz.
The differential test adds 4 mS to the denominator. A one-sided load
in the AC test forces current through the bridge.

As a numerical stress test, add `Gextra no 0 nf 0 1e-21`. At 1 Hz
the old probe current was off by 4.7%. At 70 Hz a first solve even
returned zero. Both outputs can pass a relative check while their
difference is wrong. If a failed row's current scale is smaller
than an original voltage product, or the first pass shows zero scale
from cancelling nonzero terms, Mirch now retains product and sum
tails on every row to form a correction. The original balance checks
still decide acceptance. The two supernode equations
predict −100.56666 − j21.01889 yA at 70 Hz. The observed relative
error was 6.91 × 10⁻¹⁵ or less. The two-word response still limits
resolution. At 10⁻²⁴ S, 24 of 101 log-spaced points from 1 Hz to
1 MHz gave `E_RESIDUAL` on the same circuit.

A voltage constraint can also hide a weak bridge. Put 1 V across two
1 Ω / 1 Ω dividers and add a 10²¹ Ω shunt to tap a. At `d643c49` a
unity voltage amplifier sensing a minus b returned 0 V although
`1/(2+g) − 1/2 = −g/(4+2g)` for shunt conductance `g`. On the first
solve Mirch checks for opposing products on branch equations as well
as current balances. Unless the two voltages already share a common
coordinate, cancellation can trigger an expanded correction. The
[AC test](check.py) gets −2.5 × 10⁻²² V and adds equal shunt capacitors
to test both quadratures. This remains a local cancellation screen.

For [noise](../noise/check.py), a near-null adjoint gain `zᵀb` gets
the correction `xᵀ(c − Aᵀz)` using the unit response `x`, observation
`c` and the original unmerged matrix entries. The remaining error
depends on both solve errors. The weak bridge gives −2.5 × 10⁻²² V/V.
Input-referred noise stays unavailable with `uncertain_gain`.

Widening every failed correction also disturbed the idle filter
states of a terminated two-port at `d85c9ec`. Uniformly tiny terms
on an undriven stage need the ordinary local correction. Replay
`python3 tests/consolidated/channels.py out/mirch --case 9`. All 46
midpoints now pass, with maximum absolute S error 7.78 × 10⁻¹⁶.

This sufficient test can miss equalities. A loaded divider can round
both terminals to the same high word. When that would leave just a
shunt on a nonzero node, the solver tries keeping those terminals
separate. A buffered 1 Ω and 10¹⁹ Ω monitor works on the common-mode
case. Raising the second resistance to 10²³ Ω still gave `E_RESIDUAL`
in a 10 Hz to 1 GHz sweep with 80 points.

Run `python3 tests/stb/check.py out/mirch` and
`python3 tests/ports/check.py out/mirch` after `make`.
The [loop tests](../stb/check.py) check zero common-mode return and a
deliberate feedback path, then a DC return ratio of 10 that falls to
5 under load. The [port tests](../ports/check.py) check a 0.5 ns line
with unit forward gain at 10 MHz and reverse gains of 0, 10⁻¹⁹ and 1.
The original isolator gave S21 = 0.9995065603657316 − j0.0314107590781283
and S12 = 0, as expected from propagation in one direction. Across 301
log-spaced points from 1 kHz to 2 GHz its largest absolute wave error
was 7.34 × 10⁻¹⁶. The two original transconductance loops agreed with
the three-pole transfer within 2 × 10⁻¹⁵ absolute across 201 points.
The MOS common-mode probe found no resolved return through the probes.
Its separate linear stability report still found two growing modes.

## Lossless lines

Four-terminal `T1 a b c d z0=50 td=1n` devices propagate differential
traveling waves with a factor exp(−jωTD) in either direction. Two port
current unknowns avoid singular admittance coefficients at half- and
full-wave frequencies. AC uses the same zero-delay bias solution as
transient initialization. The checks include reversed terminals, three
loads and a DC offset.

## Reproduce the comparison

Supply the two optional executable paths to run the competition.

```sh
python3 tests/ac/ladder.py --ngspice /path/to/ngspice-47 \
  --xyce /path/to/Xyce-7.10.0 > out/ac.jsonl
```

A 1 V AC source drives N series resistors of 1 kΩ/N. Each section ends in a
1 nF/N capacitor to ground. At ω = 10⁶ rad/s, measure the far voltage and
the current entering the positive terminal of the source. For a reference
independent of either solver, the finite difference equation is
`V[k−1] + V[k+1] = (2 + j/N²)V[k]` with `V[0]=1` and `V[N+1]=V[N]`.
Its solution is `V[k]=cosh((N+½−k)h)/cosh((N+½)h)` with
`h=2 asinh(√j/(2N))`. The script evaluates source current using a
difference-of-coshes identity to preserve small voltage drops.
Require complex errors ≤100 nV and ≤100 pA respectively.

[Raw trials](results.jsonl) used revision `71f85ec` with the Makefile defaults
(GCC 13.3, C++20, -O3), ngspice 47 with KLU and Xyce 7.10.0 serial with
default AC settings. The record identifies the executables by hash, including
the Xyce wrapper. Three shuffled rounds used one thread, fresh processes
and ordinary filesystem caches on a shared Linux host. The clock includes
Python worker startup, deck generation, simulator execution, reading the four
result components and shutdown. Scoring runs outside the clock.
Memory is maximum child peak RSS observed by the worker, in MiB.
The table reports median time and full range. All 24 trials passed.

| Sections | Method | ms (range) | MiB | Max error V | Max error A |
|---:|---|---:|---:|---:|---:|
| 10k | Mirch tree | 38.8 (36.5–39.3) | 18 | 4.8e-14 | 2.2e-16 |
| 10k | Mirch generic | 43.6 (42.7–45.4) | 19 | 5.9e-11 | 1.4e-13 |
| 10k | ngspice | 154 (148–158) | 184 | 3.9e-11 | 4.7e-14 |
| 10k | Xyce | 314 (313–326) | 138 | 1.2e-11 | 2.0e-14 |
| 100k | Mirch tree | 201 (189–203) | 102 | 4.2e-13 | 2.1e-15 |
| 100k | Mirch generic | 252 (243–276) | 166 | 1.3e-9 | 1.7e-12 |
| 100k | ngspice | 1435 (1427–1507) | 1744 | 1.1e-9 | 2.2e-11 |
| 100k | Xyce | 3565 (3557–3695) | 874 | 3.5e-9 | 3.8e-12 |

This trial covers one frequency, two ladder lengths and cold invocations.
No advantage is established for meshes, sweeps, nonlinear analysis or
different solver options.

[Native compact cascades](cascade.md) now support named internal nodes and
sparse edits. The follow-up compares expanded and compact inputs, including
a load at every internal node and a 1,024-case trillion-section sweep.
