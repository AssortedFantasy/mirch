# Can a fixed configuration bit change the fastest switch size?

A synthetic 16-bit routing bus shares a single six-transistor SRAM cell
across sixteen 2:1 NMOS muxes. Its bit stays high in every experiment.
**Which pass transistor is faster depends on how many data lanes move.**

Each entry gives the delay from the launch ramp midpoint to the last
rising output midpoint, then the minimum voltage on the high select.
These are refined ngspice 47 values for the [SKY130 cards](README.md)
at SS, 1.70 V and 85 °C. Both switches in every lane have the same size.

| Select drive and traffic | Two parallel NMOS units | Five parallel NMOS units |
|---|---:|---:|
| Ideal voltage sources, 16 lanes switch | 264.513 ps, 1.700 V | **230.702 ps**, 1.700 V |
| Shared SRAM, only lane 0 switches | 271.096 ps, 1.666 V | **234.471 ps**, 1.642 V |
| Shared SRAM, 16 lanes switch | **430.824 ps**, 1.240 V | 456.738 ps, 1.126 V |

The falling data couples through the pass devices' gate charge to the
shared select. Its voltage drops further with the larger devices. The
data driver must discharge the mux against a PMOS keeper. At a 440 ps
deadline only the smaller of these two sizes qualifies across the three
tests. We chose this deadline after finding the reversal to illustrate
the consequence. Measuring one active lane with all the remaining devices
present still gives the wrong ranking for a simultaneous transition.

## Replay

Use the [connected study setup](CONNECTED.md#try-a-circuit) and set
`MIRCH` to the BSIM4-enabled executable. Keep the generated decks outside Git.

```sh
work=$(mktemp -d)
python3 bench/pdk/connected.py "$cache" --mirch "$MIRCH" --ngspice "$NGSPICE" \
    --cases select2_all select5_all select2_ideal select5_ideal select2_solo select5_solo \
    --step 5 --rtol .0005 --atol 1e-5 --ng-step 2 --ng-rtol 1e-7 --repeat 3 \
    --show --emit "$work/decks" --report "$work/explicit.json"
"$MIRCH" run "$work/decks/select5_all-mirch.cir"
```

Read `delay_s`, `select_min_v`, `deadline_margin_s` and `on_time` under
`quantities` in the JSON report. The trace check counts all midpoint
edges on both configuration nodes and all sixteen outputs, including the
fifteen expected to stay quiet in the solo cases. Require both storage
nodes within 1 mV of their rails immediately before launch. The largest
observed initial deviation there was 0.240 mV. No bit flips occur.

We used the [connected measurement budgets](CONNECTED.md#what-the-checker-measures)
and required the same deadline verdict. At ngspice ABSTOL 1 fA,
`select2_all` stalled at 10 fs with a timestep error on the wordline
source. The bus cases use 100 fA for all ngspice runs. With the 3 ps and
1 ps reference caps and respective relative tolerances 10⁻⁶ and 10⁻⁷,
the last refinement consumed under 10% of each budget. Both candidates
passed all six cases. Mirch differed from the reference by at most
0.008 ps, 7.65 µV and 0.053 fC. The engines share BSIM4v5 equations.

## What the circuit assumes

The [generator](networks.py) uses 150 nm length, 650 nm NMOS and 1 µm
high-threshold PMOS units with the pinned wrapper defaults. Multiplicity
scales identical parallel devices. The storage pair uses the HD inverter
connections. Its access devices start on with opposite bitline voltages
and turn off from 200 to 250 ps. Each select net has 8 fF of lumped load.
The supply is ideal. Measured energy covers Vdd alone, excluding independent
stimuli and any ideal select sources.

An 80 ps rising input ramp begins at 1 ns. Each moving lane has a double
strength inverting driver loaded by 1.5 fF. The unselected data input
stays high. The mux node has 8 fF of load, a unit receiver inverter and
a single PMOS keeper driven by that receiver. Each output sees 4 fF.
This is one edge at one corner. There is no extracted layout, mismatch,
independent noise, select buffering or skew. The low select dips to
−142 mV in the five-unit simultaneous case. These are numerical stress
cases with no silicon reliability or general sizing recommendation.

## How many lanes have to move?

`--group-lanes` uses one representative per distinct input in this
generator. All lanes within a group have the same initial state, devices,
load and stimulus. Multiplying **every local transistor multiplicity
and capacitor** by the group size scales the local current and charge
equations uniformly. It sums all contributions to the shared rails
and storage nodes. Keep the cell and the 8 fF select loads unchanged.
With sixteen simultaneous transitions the generator emits 13 MOS cards
instead of 118. With one moving lane it emits 20, including a second
representative for all fifteen quiet lanes.

The flag applies to both timed simulators. The reference always has
sixteen explicit lanes. Each physical output is compared against its
group representative, including edge count via the two trace audits.
This constructs a synchronized solution. Independent mismatch, unequal
loads, wiring resistance between select taps, distinct input history or
lane-specific noise would require separate groups or a different model.
There is no proof that an asymmetric perturbation decays.

Continue in Bash with the same cache and work directory. The second
command covers every intermediate number of simultaneously moving lanes.
The last command checks the closest pair explicitly with tighter controls.

```bash
python3 bench/pdk/connected.py "$cache" --mirch "$MIRCH" --ngspice "$NGSPICE" \
    --cases select2_all select5_all select2_ideal select5_ideal select2_solo select5_solo \
    --step 5 --rtol .0005 --atol 1e-5 --ng-step 2 --ng-rtol 1e-7 --repeat 3 \
    --group-lanes --reuse "$work/explicit.json" --report "$work/grouped.json"
python3 bench/pdk/connected.py "$cache" --mirch "$MIRCH" --ngspice "$NGSPICE" \
    --cases select{2,5}_n{2..15} --group-lanes --step 20 --rtol .005 --atol .0001 \
    --ng-step 20 --ng-rtol 1e-5 --report "$work/traffic.json"
python3 bench/pdk/connected.py "$cache" --mirch "$MIRCH" --ngspice "$NGSPICE" \
    --cases select2_n14 select5_n14 --step 1 --rtol .0001 --atol 1e-6 \
    --ng-step .5 --ng-rtol 2e-8 --report "$work/boundary.json"
python3 bench/pdk/front.py "$work/explicit.json" "$work/grouped.json"
```

All 34 grouped cases passed. The five-unit switch wins for 1–13 active
lanes, the two-unit switch for 14–16. The closest difference, **1.604 ps**,
is smaller than two 1 ps crossing allowances. Check it separately. On
14 lanes, reducing the ngspice cap from 3 ps to 1 ps moved each delay
by under 0.020 ps. At 0.5 ps both ngspice measurements were within
0.005 ps of those references. Explicit Mirch gave 404.354 and 405.958 ps,
within 0.003 ps. This empirical refinement check covers numerical drift
for the circuit as written.

For the first six cases, the ranges below span the six three-run median
[full script times](CONNECTED.md#what-the-checker-measures) in milliseconds.
Both representations used the same settings per simulator. The shared
Linux host was unpinned, with Mirch binary SHA-256 beginning `d2909349e813`
and ngspice 47 KLU beginning `485112f15405`. Compare the representation
within each engine. Neither engine's settings were optimized.

| Candidate | Explicit ms | Grouped ms | Maximum simulator RSS across both |
|---|---:|---:|---:|
| Mirch | 208–266 | 103–184 | 28,600 KiB |
| ngspice | 478–513 | 108–169 | 28,572 KiB |

Grouped Mirch differed from the explicit references by at most 0.008 ps,
8.09 µV and 0.051 fC on these six cases. On the grouped five-unit solo
case, the median simulator process took 46 ms of a 110 ms script. At
this size, startup and script work can cost more than the solver.

## What if one lane has a longer route?

An outside review suggested increasing one moving mux load from 8 to
11 fF. Keep 14 of 16 lanes moving, the 440 ps deadline and the shared
SRAM. Each row sets both pass devices on **every** lane to the same
multiplicity. Here are the last rising output delays in ps from the
[new replay](skew.py). The review selected the load near this boundary
after exploring neighboring cases.

| Units | 11 fF Mirch | 11 fF ngspice | 12 fF Mirch | 12 fF ngspice |
|---:|---:|---:|---:|---:|
| 1 | 572.480 | 572.479 | 593.124 | 593.123 |
| 2 | 448.640 | 448.640 | 463.385 | 463.385 |
| 3 | **436.235** | **436.234** | 450.577 | 450.576 |
| 4 | 440.774 | 440.773 | 455.503 | 455.503 |
| 5 | 450.237 | 450.236 | 465.566 | 465.565 |
| 6 | 461.318 | 461.317 | 477.296 | 477.295 |

The original two candidates both fail at 11 fF. Three units pass.
At 12 fF all six fail. **Can the bus still meet the deadline?**

Leave fifteen lanes at two units and give the 12 fF lane three.
Its delay drops to 388.593 ps. The ordinary lanes now finish last at
409.291 ps. Giving the loaded lane five units speeds it up to 344.266 ps
but slows the bus to 421.670 ps. The shared select dips another 8 mV.

### Can a quiet lane pay for the extra units?

Take one unit from each pass device on a quiet lane to keep the total
at 64 parallel NMOS units across the 32 switches. Now swap which lanes
are quiet. The table uses refined Mirch delays. Every run contains
all 118 MOS cards. Ordinary lanes are interchangeable by relabeling,
so four runs cover all 120 ways to choose two quiet lanes in this model.

| 12 fF lane | Donor | Masks | Bus delay with donor | Without borrowing |
|---|---|---:|---:|---:|
| Moves | Quiet | 14 | 410.599 ps | 409.291 ps |
| Moves | Moves | 91 | 760.802 ps | 409.291 ps |
| Quiet | Quiet | 1 | 404.354 ps | 403.082 ps |
| Quiet | Moves | 14 | 743.964 ps | 403.082 ps |

Borrowing misses the deadline on all 105 masks that move the donor.
With one extra unit on each loaded switch and every other switch left
alone, all 120 pass. The count assumes simultaneous identical ramps
and identical ordinary lanes. It gives no traffic probabilities or
guarantee for unequal arrival times, other corners or a physical layout.

### Replay the unequal loads

Use the same setup as [above](#replay). The default includes 8 and 10 fF
controls. Use `--cases` to select rows and `--json` for full precision,
per-lane delays, traces' measurements and deck digests.

```sh
python3 bench/pdk/skew.py "$cache" --mirch "$MIRCH" --ngspice "$NGSPICE"
python3 bench/pdk/skew.py "$cache" --mirch "$MIRCH" --ngspice "$NGSPICE" \
    --cases 11f_m4 --quarter --json
```

The checker counts edges independently from each trace, including both
quiet outputs. It applies the connected budgets between engines and one
tenth within each engine across step caps (2 and 0.5 ps for Mirch,
1 and 0.5 ps for ngspice). All four verdicts must agree and the smallest
absolute margin must exceed ten times the observed delay range. Across
32 cases the widest range was 3.64 fs and the largest refined difference
was 0.92 fs. This measures numerical drift with shared device equations.

The four-unit miss at 11 fF is smaller than the usual 1 ps crossing
budget. At 0.25 ps caps both engines gave 440.774 ps. An attempt at
ngspice relative tolerance 5 × 10⁻⁹ stalled on the wordline source at
200 ps. The extra grid keeps its relative tolerance at 2 × 10⁻⁸.
