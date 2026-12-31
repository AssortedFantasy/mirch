# When is a coupled wire late?

The [SPEF reader](../../docs/spef.md) feeds the ordinary transient
solver. This opt-in experiment uses public extractions with synthetic
stimuli. No layout data or cell libraries are needed in the repository.

## Try a routed pair

```sh
mkdir -p out/spef
sta=https://raw.githubusercontent.com/The-OpenROAD-Project/OpenSTA/80ffd6de1bec95ecd3b2db9fecfd841543eb8b07
curl -fL "$sta/examples/gcd_sky130hd.spef.gz" -o out/spef/gcd.spef.gz
python3 bench/spef/drive.py out/spef/gcd.spef.gz --pair 'req_msg[17]' 'req_msg[23]' --refine
```

The two nets have 9.744 fF of mutual capacitance in two physical
capacitors. The cut grounds another 0.247 fF from five records.
A 500 Ω source drives each input. A 3 fF load supplements the wiring
on one receiver per net. One-volt ramps start at 10 ps and last 10 ps.

| Neighbor activity | req_msg[17] reaches 0.5 V |
|---|---:|
| Rising with the victim | 19.766 ps |
| Held low through 500 Ω | 22.309 ps |
| Falling against the victim | 27.651 ps |

At a 25 ps deadline, changing only the pattern flips the decision.
The quiet neighbor's receiver peaks at 194.067 mV. A grounded coupling
approximation cannot predict that glitch. Tighter trapezoidal integration
changed the three crossings by less than 0.016 fs and the peak by
0.34 µV. Both methods use the same imported network. These timings
depend on the chosen drivers, loads, slew and boundary conditions.

## Was it reasonable to cut those five capacitors?

Repeat the pair command with `--full` to include all 288 nets, driving
the other 286 low through 500 Ω each. The largest observed crossing
change was 0.208 fs. The quiet peak changed by 0.14 µV, smaller than the
change with refinement. This checks the decision for quiet surroundings.
It gives no bound on simultaneous switching elsewhere.

As another control, ngspice 42 Gear on the emitted two-net circuit gave
19.7663, 22.3095 and 27.6508 ps. Use `.tran 0.005p 200p 0 0.005p` with
`reltol=1e-8 vntol=1e-10 abstol=1e-16` and measure the first rising 0.5 V
crossing. Increasing the step ceiling to 0.02 ps kept those displayed
crossings and moved the quiet peak from 194.0669 to 194.0672 mV.
This checks integration independently but shares the extracted topology.

## Did every clock receiver make it?

```sh
python3 bench/spef/drive.py out/spef/gcd.spef.gz --pair clknet_2_0__leaf_clk 'dpath\.a_lt_b\$in0\[2\]' --deadline-ps 25
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy python bench/spef/gcd_check.py out/spef/gcd.spef.gz
```

On the opposite transition the first receiver, `_444_:CLK`, reaches
0.5 V at **24.976 ps**. At 25 ps it reads 500.877 mV. Seven of the nine
receivers are still below threshold. The last one, `_416_:CLK`, reads
481.242 mV and crosses at **25.499 ps**. Keeping all 288 nets with
`--full` gives 24.957 ps and 25.480 ps respectively, with the same seven
misses. Every receiver makes it when the neighbor rises or stays low.

The original load on the first receiver of each net stays in place.
Try `--load-each` to place 3 fF on **every** receiver. Now even the quiet
case is late, at 33.829 ps on the two-net cut. Use `--skew-ps 10` to
delay the neighbor by 10 ps. The report separates the first rise from
staying above 0.5 V through 200 ps. Missing events keep their status.
There is no latest arrival if some pins never settled.

The [independent clock check](gcd_check.py) reads the pinned gzip file
directly, stamps each net's own capacitor rows and solves the symmetric
conductance-normalized modes. All 54 receiver comparisons (two cuts,
three patterns, nine pins) agreed on the deadline. With sampled integration the largest differences were 0.007 fs in
crossing time and 0.012 µV at 25 ps. Searching the continuous RC
response for the final in-band interval gave differences below 0.001 fs
and 0.001 µV on the same test. This checks the assumed RC network
and stimulus. A [quiet victim](../../tests/extracted/forest.py) tests
what the clock case cannot catch. Its last threshold crossing occurs
after an excursion entirely between two source breakpoints.

## Which flip-flop captures the new data?

Keep the same public GCD file. Replace the synthetic loads above with
the four [pinned SkyWater HD schematics](../../docs/pdk.md#run-an-unmodified-sky130-hd-schematic)
called out by SPEF. Run [clock.py](clock.py) on a BSIM4 build. The setup
downloads process cards and the HD archive once.

```sh
out/mirch pdk init sky130 out/clock --all-corners --cache out/skyhd-cache --fetch
out/mirch pdk cells out/clock --cache out/skyhd-cache --fetch > out/clock/cells.txt
python3 bench/spef/clock.py out/spef/gcd.spef.gz out/clock --cache out/skyhd-cache
```

The testbench connects a `clkbuf_4` to nine `dfxtp` cells in three sizes.
The same 50 ps data ramp drives all D inputs. The first clock establishes
zero. Read each Q at 2.95 ns after the second rising edge. A value between
10% and 90% of the 1.8 V supply prints as `?`. Each output sees 3 fF.
Only the clock wire is extracted. The cut grounds 30 outside capacitor
plates totaling 6.050 fF. The host script reports every pin time, Q
voltage and assumption needed to distinguish a failed run from a missed
capture.

| Start of data ramp | Ideal wire | Stitched clock, TT |
|---|---|---|
| 2190 ps | 000000000 | 111111111 |
| 2217.5 ps | 000000000 | 001111111 |
| 2218 ps | 000000000 | 000110000 |

The bit order is `_444_ _434_ _430_ _416_ _432_ _414_ _418_ _429_ _445_`.
At 2218 ps only `_416_` and `_432_` capture a one. Their clock edges
arrive near 2265 ps. With the ideal wire all nine see the edge near
2224 ps. Keeping the wire and changing the process to SS gives nine
ones, while FF gives nine zeros.

```sh
python3 bench/spef/clock.py out/spef/gcd.spef.gz out/clock --cache out/skyhd-cache \
  --launch-ps 2218 --modes manual stitched --methods auto trap fine
```

`manual` reconnects every terminal explicitly using the same RC elements.
`fine` tightens both tolerances by four. On Linux x86-64 both split
patterns survived manual connection, trapezoidal integration and the
tighter BDF run. These checks share the device equations. A different
clock neighbor, supply network, transistor layout or data path could
move this narrow aperture. Use the results for this controlled
capture experiment only.

## Drive the entire network

```sh
curl -fL "$sta/test/ihp-sg13g2/designs/i2c.spef" -o out/spef/i2c.spef
road=https://raw.githubusercontent.com/The-OpenROAD-Project/OpenROAD/4460b8d2aecd54f76ddc6b7095c270bd75c1940d
for file in Element MockArray; do
    curl -fL "$road/openroad/dbSta/test/$file.spef" -o "out/spef/$file.spef"
done
for file in gcd.spef.gz i2c.spef Element.spef MockArray.spef; do
    python3 bench/spef/drive.py "out/spef/$file" --refine
done
```

The [driver](drive.py) finds one source on each net by pin direction.
All drivers rise together. It keeps every wire and samples roughly
20 receiver crossings over 200 ps. The first elapsed time includes
reading the extraction, generating SPICE, running Mirch and reading JSON.
The optional reference uses trapezoidal integration at relative tolerance
1e−6 and absolute tolerance 1e−9. Reference time is excluded.

| Input | Nets | Nodes in wires | Method | Steps | Elapsed | Max crossing difference |
|---|---:|---:|---|---:|---:|---:|
| SKY130 GCD | 288 | 1,478 | BDF | 367 | 0.47 s | 0.012 fs |
| IHP I²C | 945 | 4,987 | BDF | 384 | 4.59 s | 0.010 fs |
| Element | 1,512 | 7,378 | SDIRK2 | 2,822 | 1.39 s | 0.006 fs |
| MockArray | 7,298 | 29,274 | SDIRK2 | 3,368 | 6.98 s | 0.007 fs |

Single exploratory runs on Linux x86-64 with other work running.
Times vary. Before the [dispatch change](../../src/trajectory.cpp)
on base `4c8bbf8`, SDIRK2 used 6,790 and 6,925 steps respectively
on the first two decks, about 6.6 and 71 s including deck preparation.
For these two, BDF with 100× tighter tolerances also agreed with the
new default to within 0.01 fs on the sampled crossings.

BDF is eligible after structural methods decline on passive RC with
resistively isolated PULSE or PWL voltage drive, grounded voltage sources,
positive shunts at both ends of every coupling capacitor and ordinary
DC initialization. The last two files have no mutual capacitance.
On `264b6fe`, forcing BDF on MockArray at `tran.rtol=1e-7 tran.atol=1e-10`
gave `E_NEWTON` near 28.96 ps. The corresponding Element trial exceeded
155 s. Keeping both words of each node voltage for contact currents as
well as capacitors took 734 and 695 steps respectively. Compared to
the trapezoidal run above, the maximum difference on the same receiver
sample was 0.006 fs. These are synthetic loads. Two integrators agreeing
on a receiver says nothing about an unmeasured receiver on the same net.

## Isolate work behind an ideal driver

The earlier timings above include integrating every wire. Repeating the
same driver with the core CLI before and after enabling `rc-forest` gave
the following medians on Linux x86-64. Each time includes Python startup,
parsing, generation, a fresh simulator process and consuming the report.
The base is `55437ce`. Three interleaved runs per binary used identical
public inputs and the default sample of 21 receivers.

| Input | Free nodes retained | Base | RC forest | Largest crossing change |
|---|---:|---:|---:|---:|
| Element | 113 / 7,378 | 1.443 s | 0.146 s | 0.0034 fs |
| MockArray | 84 / 29,274 | 6.710 s | 0.491 s | 0.0015 fs |

An ideal voltage source fixes its rail independently of the current
drawn by other trees. Remove that boundary when finding connected
components, **keeping every coupling capacitor** between free nodes.
Check all the resistive paths to ground or a prescribed rail, even in
components with no voltage observation. A source current request or
missing DC return declines this method. Resistive loops use
[mesh coordinates](#check-a-distributed-supply-and-return).

Then find [articulation points](../../src/extraction/rc_boundary.hpp)
on the full R+C graph. A passive block that touches the measured network
at only one junction has zero net terminal current except for imposed
current sources. Sum KCL inside it to transfer each injection through
that junction, including current between two different blocks. Retain
all paths between probes and connections to fixed voltages, including
grounded capacitors. The [graph test](../../tests/extracted/check.cpp)
also finds this set by enumerating simple paths on small random graphs.

For example, [24 asymmetric current loops](../../tests/extracted/forest.py)
on a common 1 PΩ return leave one observed node of 49. With one ramping
capacitor plate, the crossing of 0.632122 V is at 0.999993917633153 s.
On Linux x86-64, `89e2d24` fell back to time stepping and missed the
crossing. With the cut, Mirch gives 0.999993917633153 s. An observation
inside a loop would require solving that loop too.

Inside each measured component, let B accumulate drops along the tree
with an edge weight of √R. For y in these coordinates the voltage is
By. The conductance becomes the identity, and the equation becomes
(BᵀCB) y′ + y = f. The symmetric time constants include zero for
algebraic taps. Each PULSE or PWL ramp advances the modal response
directly. Check each eigenvector against the original capacitors. A
residual vector times a scalar waveform is filtered by unit-gain
low passes in these coordinates. Its contribution in 2-norm is at most
the vector norm times the maximum input magnitude. For a unit ramp the
modal derivative is at most the reciprocal ramp duration. Accumulate
the resulting voltage allowance over successive ramps, declining
the reduction when it is too large.

Run the [algebraic tap and independent-source tests](../../tests/extracted/forest.py)
with `python3 tools/test.py extracted`. For a comparison on fully
observed trees use `--methods extract bdf` in the command below.

## Project a coupled network

With essentially the entire design connected by capacitance, splitting at
ideal drives saves little. Repeating the same three-run comparison with
the [rational projection](../../src/extraction/rc_projection.hpp) on base
`f790720` against the original `55437ce` core gave these end-to-end times.

| Input | Largest component | BDF | RC Krylov | Largest crossing change |
|---|---:|---:|---:|---:|
| SKY130 GCD | 1,445 | 0.519 s | 0.215 s | 0.0042 fs |
| IHP I²C | 4,457 | 4.558 s | 0.489 s | 0.0033 fs |

Use tree sweeps to apply M = BᵀCB without forming its matrix. Build a
basis from the input using shifted solves and polynomial steps. For
the shifted solves, grounding the mutual plates gives an inexpensive
tree preconditioner. The actual operator retains both plates. Each
input direction gets at most 126 modes. For a unit slope with projected
modes u, time constants τ and weights a, the residual is

    M(f − Σ a u) + Σ a (M u − τ u) (1 − exp(−t/τ)).

The residual vectors are often almost parallel. Keep signed sums on
their dominant axis and bound the other components by their norms.
The [envelope](../../src/extraction/rc_bound.hpp) bounds the signed
exponential and its scaled derivative between samples. A finite ramp
uses two opposite changes of slope. Accumulate their allowances and
return to the sampled solver if the voltage allowance exceeds a quarter
of the absolute tolerance. This is an a posteriori estimate in floating
point. It does not bound timing error on an arbitrarily flat waveform.

For a denser independent check, run the command below. On Linux x86-64,
100 networks selected the projection, with a largest voltage difference
of 57 pV over 36,582 samples. The test also reports fallbacks separately.
The [191-terminal bus](../../tests/extracted/forest.py) checks five pulses
and a fifth crossing against the cosine modes of a path Laplacian.

```sh
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy python bench/spef/modes.py out/mirch --count 100 --nodes 128 512 --stride 6 --methods extract --jobs 4
```

## Independent prediction

```sh
OPENBLAS_NUM_THREADS=1 uv run --no-project --with numpy python bench/spef/modes.py out/mirch --count 256 --jobs 4
```

The [modal check](modes.py) builds two irregular trees, couples them,
factors the capacitance matrix and diagonalizes the transformed
conductance matrix. Each independent decay mode has a closed-form ramp
response. This bypasses the SPEF reader and tests the method decision on
ordinary native decks. Across 20,776 samples, the maximum absolute
voltage errors were 0.682 µV with automatic selection and 4.63 µV with
explicit SDIRK2. Step counts totaled 96,417 and 591,873 respectively.
For independent parser checks see the [analytical pair, mesh, pin and
mirrored-capacitor tests](../../tests/spef/check.py).

## Query a large die

```sh
python3 bench/spef/scale.py generate out/bus.spef --banks 10000 --segments 12
/usr/bin/time -v python3 bench/spef/scale.py check out/bus.spef --queries 1000
/usr/bin/time -v out/mirch spef out/bus.spef --index out/bus.spefi
/usr/bin/time -v python3 bench/spef/scale.py check out/bus.spefi --queries 1000
```

[Each bank](scale.py) has four parallel lines with periodic transverse
coupling. Half of the mutual capacitors have mirrors. Query from either
side, follow two hops and drive alternate lines in opposite directions.
By symmetry the transverse mode gives each tap a capacitance of
`Cg + 4 Cc`. The independent check sums the longitudinal sine modes of
a ladder with one driven and one open end, convolved with a 10 ps ramp.
Each transient checks all four endpoints. The default checks ten solves.

### Measurements on the generated buses

On Linux x86-64, the 40,000 nets above had 1.68 million R and C
records. Direct reading, 1,000 queries and ten transients took 9.96 s
and peaked at 1,047 MiB. Building the snapshot once cost 20.4 s and
29 MiB. From a new process the indexed work took 0.88 s and 24 MiB.
These are single wall times with warm filesystem pages. Retaining an
already loaded in-memory design is cheaper per query.

At revision 7222648, 65,536 banks of 16 segments held 14,680,064
records, including 2,097,152 mirrors. Generating the 508 MiB input took
3.82 s. Building a 529 MiB snapshot took 173 s and 60 MiB. In a new
process, 4,096 queries with 64 solves took 4.49 s at 25 MiB. The largest
endpoint discrepancy was 1.34e-15 V. The memory figures are peak RSS.
Temporary storage for ownership and coupling joins is additional.

### A wide bus and a long line are different problems

For a single very long bus, try the min column with one query.

```sh
python3 bench/spef/scale.py generate out/long.spef --banks 1 --segments 4096
python3 bench/spef/scale.py check out/long.spef --corner min --queries 1
```

A finite ramp leaves the difference of two ramp errors. When every
remaining observation starts well after the ramp, use the integral of
the existing slope bound between their ages. For age a after a ramp
of duration w, integrating B/t costs B log(1 + w/a). Keep the uniform
bound through the ramp and whenever it is smaller. The
[256-section regression](../../tests/extracted/forest.py) also changes
a future edge after the last sample.

At 4,096 segments per line the script took 93.15 s on the d943491 path,
returning a 0.96 µV discrepancy via SDIRK2. The baseline experiment
recorded the result even past the check's 0.1 µV threshold. Revision
7222648 took 1.13 s including text parsing and gave 1.17e-14 V error
via `rc-krylov`. At 8,192 segments it finished in 2.43 s. The previous
run exceeded 180 s. These single observations include concurrent load.
An independent ARM64 execution of the indexed checks covered 1, 7, 12,
24, 96, 512, 1,024, 2,048, 4,096 and 8,192 segments at each of min, typ
and max. Across 90 transients the largest difference was 1.78e-14 V.
All are linear resistor and capacitor tests with prescribed drives.

### How long can an earlier error matter?

Two 25-section wires reach the same supply with a 10 ps skew in a
1 ms ramp. Their differential voltage is inside ±1e−17 V from 1.9 ms
onward. With binary64 intermediates on `526740d`, the sample was zero
but the settling result was uncertain. A uniform projection allowance
exceeded the entire band long after every physical mode had decayed.

A completed ramp of width `w` leaves a lag
`exp(−age/M) (I − exp(−w/M)) J` in normalized coordinates. Bound the
slowest time by `tr(M)`, using the path resistance bound for both
capacitor plates. Add the decay envelopes of the projected arms and
take the smaller of this estimate and the residual estimate. The
[skew case](../../tests/extracted/forest.py) now recovers the requested
window start with either precision. This refinement applies only if all
pending observations start after the ramp.

### Driven capacitor plates

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/modes.py out/mirch --jobs 8 --nodes 3 140 --plates --methods extract sdirk2 --count 256
```

A prescribed plate contributes both to the diagonal capacitance of
its free neighbor and to the forcing through C dV/dt. For an unbounded
unit ramp and DC response d in drop coordinates, write M = Bᵀ C B and
h for the transformed injection. The lag is forced by M d − h. Resolve
each positive mode of that vector and test its residual with the full
terminal charges, including the prescribed plates. Zero modes need no
inverse. If all capacitor drops stay fixed, the DC trajectory already
solves the transient.

For 128,443 samples of 256 random networks, the largest absolute
differences against a dense capacitance factorization were 23.2 pV for
85 direct solves, 82.9 pV for 171 projections and 3.29 µV for 256
explicit SDIRK2 solves. This checks terminal voltage, including sign,
during and after the ramp. The independent calculation uses binary64
and has its own conditioning error. In particular it cannot establish
picovolt accuracy relative to the physical layout.

## Check a distributed supply and return

```sh
python3 bench/spef/grid.py 31 --return-grid --hot --save out/power
out/mirch run out/power/grid.cir --extract --json
python3 bench/spef/grid.py 31 --return-grid --hot --method bdf
```

[The generator](grid.py) emits a SPEF mesh with 2 Ω pitch, 500 fF at
each tile and a supply connection just outside every edge. An ideal
source feeds the perimeter. Each X instance draws a pulsed current.
`--hot` raises the load in one quadrant and lowers it in the opposite
one. `--return-grid` inserts a second grid in series with the loads.
The question is when the center tile sees at least 0.99 V across its
own power pins and keeps it. Measure both rails to include return bounce.

The check projects the spatial draw on sine modes along both axes and
integrates the resulting scalar responses over the finite pulse ramps.
The simulator receives the actual netlist, including the two separate
rails and their current sources. It uses no assumptions about a square
lattice. The script reports elapsed time from SPEF generation through
reading results, excluding the independent check. These single Linux
x86-64 runs used the current-scaled loads in the generator. The sizes
have different pulse durations.

| Grid | Minimum V | Recovery | Elapsed | Largest voltage discrepancy |
|---|---:|---:|---:|---:|
| 175 × 175, uniform, ideal return | 0.925900 | 10.176 ns | 5.37 s | 5.8 pV |
| 111 × 111, hot quadrant, distributed return | 0.850581 | 4.734 ns | 3.04 s | 5.4 pV |

Mesh coordinates replace a single parent by the conductance-weighted
average of the remaining neighbors. Each star contributes a square in
the resistive energy and positive pairwise conductances. Reconstruct
updates from earlier rows, without storing all neighbor pairs. Capacitors
retain both plates in the original network. Shifted solves use the same
order for the capacitive-diagonal preconditioner. The AC path retains
its pair table. Excessive fill or a failed projection returns the
transient to time integration.

A stress case in [the extracted tests](../../tests/extracted/forest.py)
places 10 zeptoamperes on a 1 PΩ return beside a 1 A loop. Summing KCL
cancels the loop completely. The sensor still contributes 10 µV at
steady state. Carry compensated currents across junctions and send the
remainder through the strongest branch of each mesh pivot. On `79e6fff`
a three-way split shifted the 3 s reading by 110 µV. The corrected
result agrees with the one-pole prediction to 1 pV. The experiment
isolates numerical cancellation. It omits instrument leakage.

Change the connections with `bench/spef/modes.py --mesh --plates` on
the [dense control](#driven-capacitor-plates). On 512 random networks
with 3–144 free nodes (`--methods extract`), 175 direct and 337 projected
solutions differed by at most 33 pV over 259,917 samples. For an
independent bridge test, vary a cross connection from 1 µΩ to 1 GΩ
in [the focused checks](../../tests/extracted/forest.py).

An ARM64 replay covered 52 grid cases, including separate returns and
uneven loads. The maximum voltage discrepancy against the independent
sine series was 32 pV. A further 1,696 random RC meshes with driven
plates (3–384 free nodes) differed from the dense control by at most
67 pV over 316,624 voltage samples.

## Sweep a coupled bus with nonlinear drivers

```sh
python3 bench/spef/reduction.py 2048 --save out/bus
python3 bench/spef/reduction.py 2048 --refine
```

[The experiment](reduction.py) writes two mirrored distributed wires
with 72 fF to ground per lane and 72 fF between them. One lane has 750 Ω,
the other 862.5 Ω. Stitch them between two CMOS drivers and two loaded
receivers. The neighbor falls at its driver's input at 170, 230, 120 and
170 ps, with the same parsed design reused across edits. The other input
rises at 200 ps. At 2,048 sections per lane, sampling the first receiver
output at 615 ps gives 0.484, 0.635, 0.480 and 0.484 V. A decision at
half supply changes twice. Check both output edge times, the receiver
gate crossing, sampled voltage and integrated supply charge.

One x86-64 run of `530f537` with the [terminal projection](../../docs/spef.md#reuse-a-wire-with-nonlinear-drivers)
added, at 25 GHz and 1 aF. Setup generates and imports the SPEF once.
Each following time includes building its model and deck, one Mirch
process, four BDF runs and reading the results. Add setup to either
column for an independent run. Times vary by machine.

| Sections per lane | Setup | Full | Projected | Largest crossing difference |
|---:|---:|---:|---:|---:|
| 8 | 0.3 ms | 37 ms | 290 ms | 0.149 fs |
| 128 | 3 ms | 256 ms | 340 ms | 0.052 fs |
| 512 | 12 ms | 985 ms | 364 ms | 0.101 fs |
| 2,048 | 48 ms | 3,931 ms | 460 ms | 0.055 fs |
| 4,096 | 95 ms | 7,811 ms | 561 ms | 0.069 fs |

All five models used twelve poles and 137 elements. At 4,096 sections
this takes the circuit from 8,202 unknowns to 144. Across these runs the
largest sampled difference was 0.45 µV and relative charge difference
below 2e-8. With 4× tighter transient tolerances at 2,048 sections, the
differences were 0.118 fs, 0.068 µV and 3.4e-9. The timing difference
can increase under refinement. Both trajectories have numerical error.
For an independent check, [fold two separate ladders](../../tests/spef/reduced.py)
in common and differential modes and compare terminal currents and
thermal noise to the emitted model.

Two additional Linux sweeps, ARM64 and x86-64, tried 8 to 2,048
sections per lane, bands of 25, 65 and 175 GHz with 1, 0.1 and 0.01 aF
targets respectively, and both transient tolerances. Over 72 sweeps
of eight launches, no sampled bit changed. The largest differences were
0.265 fs in edge time, 0.49 µV in sampled voltage and 4e-8 in relative
supply charge. These are observations on this circuit.

### What the frequency bound covers

Let `D` map node potentials to capacitor voltage differences scaled by
`sqrt(C)`, and `B Bᵀ` be the inverse interior conductance. A resistive
star elimination yields `B` and the DC lift `H₀` from pins to nodes.
A second star elimination on capacitors gives the high-frequency lift
`H∞`. Absolute potentials of floating capacitive islands cancel on edges.
Keep the resulting terminal resistors and capacitors explicitly. With
`W = Dᵢ B`, `M = W Wᵀ` and `Z = D (H₀ − H∞)`, the remaining admittance is

```text
Y(s) − G₀ − s C∞ = s Zᵀ (I + s M)⁻¹ Z.
```

Project in capacitor coordinates starting with the columns of `Z`. For
orthonormal basis `Q`, write `X = Q (I + s Qᵀ M Q)⁻¹ Qᵀ Z` and
`R = Z − (I + s M) X`. Since `Qᵀ R = 0`, the error equals
`s Rᵀ (I + s M)⁻¹ R` in exact arithmetic. On the imaginary axis the
resolvent has norm at most one. Thus `||R||²_F` bounds `||ΔY||₂ / ω`.
Only the trailing block of the recurrence is needed for this residual.
[The implementation](../../python/mirch/_spef_reduce.py) covers the band
with dyadic intervals, summing the Taylor coefficient matrices before
taking norms and bounding the tail by a geometric series. The separate
roundoff allowance scales with network size and capacitance. It is an
estimate, particularly for extreme resistance ratios.

Diagonalizing the small projected matrix gives positive time constants.
Each term `s a aᵀ/(1 + s τ)` uses a series RC arm. Paired E/F sources
transform pin voltages and return arm current with the same gains. They
exchange zero net power. Each actual resistor contributes thermal noise.
Keeping the direct high-frequency capacitance outside these transformers
also avoids a differentiated algebraic constraint on each switching edge.

## When does compaction help?

Repeat [the whole-network runs](#drive-the-entire-network) with
`--compact --refine`. The [terminal transformations](../../python/mirch/_spef_compact.py)
preserve every capacitor plate and combine elements with the same
endpoints. On the four public designs the crossing differences between
ordinary and compact decks stayed below 1e-6 fs. Both agreed with
tighter trapezoidal integration to within 0.008 fs on the sampled edges.

| All nets, full coupling | Elements | Compact | Full elapsed | Compact elapsed |
|---|---:|---:|---:|---:|
| GCD | 3,812 | 3,812 | 169 ms | 174 ms |
| I²C | 11,257 | 11,251 | 438 ms | 441 ms |
| Element | 13,006 | 9,674 | 96 ms | 110 ms |
| MockArray | 51,230 | 36,623 | 408 ms | 490 ms |

One Linux x86-64 run per option on `55ea4b2` with compaction added.
The extra pass in Python cost more than the time saved in a single
voltage-only run. Use full extraction for such queries. The result can
change when a deck is reused or the measurement needs time integration.

The optional hybrid model splits at exposed pin voltages and ground.
Blocks under four internal nodes or above 64 distinct pins stay exact.
If a projection fails, or would not shrink both cards and unknowns,
the exact block remains. At 20 GHz and 1 aF, no projected block beat
the exact compact circuit in these four extractions. The [long
bus](#sweep-a-coupled-bus-with-nonlinear-drivers) is a counterexample.

For block `i`, let `Pᵢ` pick out its pin voltages and `eᵢ` bound its
normalized admittance error. For unit voltage and test vectors `x` and
`y`, the combined error is bounded by
`Σ eᵢ ||Pᵢ x|| ||Pᵢ y|| ≤ max_pin Σᵢ touching pin eᵢ` by Cauchy–Schwarz.
Divide each block's target by the highest candidate count at its pins.
[The test](../../tests/spef/compact.py) folds three ladders sharing one
driver, checks their summed current and exercises a failed projection.

## Stagger the neighbors

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/stagger.py 48 64 --save out/skew48
OPENBLAS_NUM_THREADS=1 python3 bench/spef/stagger.py 96 64 --mesh --current --seed 701
```

Hold the middle driver at zero. Other lanes rise or fall with overlapping
launch times and different slew rates. The grounded capacitance on each
lane is 60 fF. Each adjacent pair shares 90 fF. Resistance varies by lane
from 900 to 1,251 Ω. In the first run, a quiet receiver sees a **393 mV**
positive glitch. The [generator](stagger.py) includes both copies of each
mutual capacitor and reads back the SPEF before simulating.

For an independent prediction, use NumPy to diagonalize two small
matrices. Scale each lane voltage by the inverse square root of its
section resistance. Then the conductance is a common longitudinal
Laplacian and capacitance acts across the bus. Each pair of eigenvalues
gives one scalar decay. Convolve its exponential with every input ramp
and transform back to the quiet receiver. Compare eleven voltage samples.
The peak search itself is outside this check. `--mesh` adds longitudinal
bypass resistors. `--current` excites the far ends with current sources.

With the reciprocal solve added to `526740d`, two Linux machines (ARM64
and x86-64) each ran 444 cases. Vary the seed, lane and section counts
from 7 × 9 to 170 × 128 and both flags independently. All 888 runs used
the projection. The largest sample discrepancy was 1.4 pV. The two
schedule sets included fixed launch timings and separate random draws.

`--plates` instead moves half of each lane's ground capacitance to an
independently driven plate. The extraction cuts the external nets while
retaining the capacitors at `boundary="ports"`. Drive all resistive roots
at zero. A 96 × 64 mesh gave an 80 mV glitch at the quiet receiver. Its
sampled voltages agreed with the independent capacitive divider and
modal decay calculation to within 0.01 pV on Linux x86-64.

### Project from the receiver

In normalized coordinates the symmetric equation is `M y' + y = f`.
A voltage probe reads `gᵀ y` plus a prescribed term. Every response
operator `r(M)` is symmetric, so `gᵀ r(M) f = fᵀ r(M) g`. One projection
of `g` serves every independent launch. The time integration fallback
is unchanged. This is useful on irregular wiring where a separable
uniform-grid solver cannot apply.

For the error check take one spatial direction `z` of the residual on
a unit ramp. In the eigenbasis of the original matrix each scalar
filter has unit integral, including algebraic feedthrough. The L1 norm
of its step error is at most the variation of its ramp residual,
including the initial jump. Pair each channel with its largest launch
slope over time. By Cauchy–Schwarz the output error is at most
`||z|| TV(b) sqrt(sum_j ||f'_j||²)`, where `b` is the scalar residual
and `j` ranges over distinct drive directions at their largest slope.
The sum of squared coordinate maxima is bounded by this sum in any
orthogonal basis. Sum the bounds for the different residual axes.
[Combining the signed expansion](../../src/extraction/rc_bound.hpp)
before taking absolute values across poles avoids counting each
overlapping launch as a separate worst case.

A voltage ramp on a capacitor plate adds a derivative forcing `h`.
[Factor the capacitor graph](../../src/extraction/rc_plates.hpp) to write
`h = M u + r`. The lag now uses `f − u` while the steady solution still
uses `f`. Reapply the original capacitor equations and charge the
residual `r` at both ramp corners. Capacitive islands with no driven
plates need no inverse. A [rank-one hub](../../tests/extracted/forest.py)
checks both kinds of drive and an isolated capacitor between taps.

### Mix plates, pads and current pulses

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/irregular.py --jobs 4
```

The [irregular test](irregular.py) stamps a dense nodal reference with
SciPy. Eleven independent waveforms excite plates, current injections
and resistive pads. Some capacitor islands float and some nodes carry
no capacitor. Diagonalize the pair `(C,G)` and integrate every input
ramp analytically. Check differential samples at and between corners,
including against a moving pad.

Two changes make this family less expensive to solve.

- A difficult shifted solve can factor `G + C/s` directly. Try this
  after 20 iterations with diagonal-capacitance preconditioning. Keep
  both plates, reuse the symbolic fill and retain the iterative path
  when the union graph is too dense.
- A vector in `ker C` is constant on each floating capacitor island.
  With `L` expanding island voltages, the Gram matrix of these static
  directions in the resistive metric is `Lᵀ G L`. This is just a
  [contracted resistor graph](../../src/extraction/rc_metric.hpp).
  Project these directions out while building the basis. Keep the
  instantaneous response and check residuals on **all** original nodes.

On Linux x86-64, `a77dd79` used SDIRK2 on 18 of 108 cases. With these
changes all 108 used projection. The largest difference from the dense
reference among 7,344 samples was 0.89 pV. These cases have 53, 151 and
271 internal nodes. Use `--first`, `--seeds` and `--sizes` to change
the population, and `--keep out/decks` to save the actual inputs.

To measure the cost of retaining the modes, save a hot
[175 × 175 grid](grid.py) with `--save out/grid` and time
`out/mirch run out/grid/grid.cir --extract --json` separately. On Linux
x86-64, rotating the projected basis in tiles, releasing shifted factors
after the last projection and retaining just the requested voltages
reduced peak RSS from 316 MiB (`6e4eca4`) to 221 MiB. The five results
were identical. The full residual still uses every node.

The lifted eigenvectors are only approximately orthogonal. A second
projection of the missing forcing kept all 448 cases below on the
continuous RC paths (largest sample difference 2.72 pV on Linux
x86-64). Three had fallen back to SDIRK2 on `cff3891`. With the second
set of sizes and seeds, a further 320 cases differed by at most 3.03 pV.
Both tests use the same full residual limits.

```sh
export OPENBLAS_NUM_THREADS=1
python3 bench/spef/irregular.py --first 9 --seeds 28 --sizes 52 135 260 401 --jobs 8
python3 bench/spef/irregular.py --first 71 --seeds 16 --sizes 49 109 257 384 513 --jobs 8
```

On targets where `long double` has only 53 significant bits,
[check the residual](../../src/extraction/rc_metric.hpp) with two
binary64 words. Retain the low part through the subtraction of
`tau u` and through the plate correction. The residual still tests
the lifted modes against the original capacitors. A differential
sensor across a bare resistor can have **no** dynamic response. Try
the static solution in that direction and charge all the missing
forcing to its error allowance. The [regression](../../tests/extracted/forest.py)
checks 184.5 mV across a 123 Ω current sensor while its supply moves.

In a Linux x86-64 build with the RC module compiled using binary64
in place of extended precision, 82 of the initial 108 cases used
time integration on `888e624`. With the second word, direct reciprocity
and the static sensor check, all 840 cases in the following sweep
used continuous responses. The largest difference was 1.90 pV.
The substitution leaves the host ABI unchanged.

```sh
OPENBLAS_NUM_THREADS=1 python3 bench/spef/irregular.py --sizes 52 53 135 211 271 --seeds 42 --jobs 8
```
