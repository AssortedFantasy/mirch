# Transistor sizing under a timing and energy budget

Run a [six-stage CMOS chain](../../examples/cell/chain.cir), widen its last stage, then check a [10 µA mirror](../../examples/cell/mirror.cir) using the same NMOS model.

```sh
out/mirch examples/cell/chain.cir
out/mirch examples/cell/chain.cir Mn6.w=1.1u Mp6.w=1.87u
out/mirch examples/cell/mirror.cir Vcopy.dc=-10m
python3 bench/cell/check.py --mirch out/mirch --audit
```

These are synthetic level 1 models. At 10 fF the nominal chain's rising delay is about 124.74 ps from the 1.05 ns input midpoint, with 18.43 ps slew and 98.97 fJ drawn from the supply. The mirror should copy 9.9960911 µA at −10 mV drain offset. The drain current is the negative of `i(Vcopy)`.

## What the checker measures

The default suite has 22 cases. With `--widths 64` there are 266, in request order.

- Drive a diode-connected NMOS with 10 µA. Force a second device's drain to match the reference, shift it by −10 and +10 mV, then return to equal bias. Check the gate to 1 µV and both drain currents to 10 pA against a scalar bisection of the saturation equation. The 0 V probe in the reference branch measures the drain alone.
- In six-stage chains, sweep the final pair's widths together from 0.9 to 1.1 times nominal. Repeat the sweep alternating six and eight stages. Return to six stages at nominal width and change the output load through 10, 40, 10 fF. Test both polarities with separate 100 ps input ramps beginning at 1 ns.
- Require every stage to settle to its expected rail within 1 mV at 10 ns. Check midpoint delay and 20–80% slew to 1 ps plus 0.5%, and supply energy to 0.01 fJ plus 1%. Energy is −1.8 V times the integral of current entering Vdd over the whole 10 ns.

The [reference](reference.cpp) starts at the exact DC rails and integrates one scalar capacitor balance per stage plus the supply charge with fixed-step RK4. It checks monotonicity and linearly interpolates crossings. Refining 0.2 ps to 0.1 ps must change every answer by less than 0.1 budget. The feed-forward path also uses RK4. The separate ngspice MOS1 and circuit integration provide a cross-check with different algorithms.

All stages have an explicit 10 fF shunt except where the output load is varied. Bodies are tied to sources, and all channel models have zero body effect. The nominal NMOS is 1 µm wide and PMOS 1.7 µm wide, both 180 nm long. The unequal thresholds and conductance parameters distinguish input polarities. The ngspice deck omits TOX and overlap and junction capacitances, sets IS to 1e−30 A and GMIN to 1e−20 S and uses its nominal 27 °C. Residual junction leakage is negligible at these biases. The study addresses the solver and [sweep workflow](../../docs/research/sweeps.md). It gives no process-specific delay prediction.

## Choosing a solver

All timed Mirch runs use `--batch`. Omit the solver flag for automatic routing.
On this suite that selects `feed-replay` for every transient, even without
`--reuse`. Use `--generic` to require the integrated SDIRK2 transient.
`--feed` explicitly selects scalar RK4 and `--feed --reuse` requests
trajectory replay. Independently, `--reuse` lets an unchanged deck use its
previous source snapshot. The four mirrors use the operating point solver.

The JSON report includes raw SI values, fractions of each budget, simulator
flags, actual per-case methods, replay grids, deck and script hashes,
executable hashes, elapsed nanoseconds and Linux worker and child high-water
RSS in KiB. The peaks can overlap and include inherited pages. Any missing
result, solver failure or score above one fails the check.

Each timed script starts a fresh Python worker, generates decks and commands,
launches one simulator, consumes all results, serializes the report and exits.
The clock stops after the parent decodes it. Consecutive geometry edits use
instance overrides or ngspice `alter`. A change of topology or polarity loads
a new deck. Use `--reload` to reload every deck. The maximum step is in ps
and also sets the ngspice output step. The ngspice mirror uses reltol 1e−9.

Reference construction, scoring and `--audit` run outside the clock.
The audit compares the first batch with a fresh process per case, including
the numerical method. A cached run gets a fresh one-row session. SDIRK2
and ngspice also get a separate trace check for a unique crossing in the
correct direction at each threshold. The ngspice time output has six
significant digits here, so interpolation must agree within 6 fs.
Feed trajectories have no trace. Asking for one would change the solver.

## Reproduce the comparison

Use Linux, Python 3.10+, C++20 and [ngspice 47 with KLU](../../docs/references.md).
A plain `make` provides `out/mirch` for the level 1 tests. To compare the
[combined model build](../../docs/models.md#build-the-example-once) instead,
set `MIRCH=out/models/bin/solver`. Keep the two runs' reports separate.

```sh
make -j4
run_cell_pair() {
    label=$1 rtol=$2 atol=$3 ng_rtol=$4
    shift 4
    python3 bench/cell/check.py --mirch "${MIRCH:-out/mirch}" \
        --ngspice out/references/bin/ngspice-47 --widths 64 --repeat "${CELL_REPEATS:-5}" \
        --audit --step 10000 --rtol "$rtol" --atol "$atol" --ng-rtol "$ng_rtol" \
        --report "out/cell-$label.json" "$@"
}
run_cell_pair generic .01 .001 .00015 --generic
run_cell_pair scalar .001 1e-5 .00015 --feed
run_cell_pair auto .001 1e-5 .00015
run_cell_pair auto_reuse .001 1e-5 .00015 --reuse
run_cell_pair feed_reuse .001 1e-5 .00015 --feed --reuse
run_cell_pair generic_reuse .01 .001 .00015 --generic --reuse
run_cell_pair tuned .04 .004 .00021 --generic
run_cell_pair tuned_reuse .04 .004 .00021 --generic --reuse
run_cell_pair quick .01 .015 .00016 --generic --reuse
run_cell_pair replay_tuned .001 1e-5 .00021 --reuse
```

## Combined build at `759dfbb`

At the historical controls, **SDIRK2 took 193.20 ms versus 241.83 ms for
ngspice** on 266 cases, a 1.25× advantage. The earlier
[common-build comparison](../../docs/results.md) measured 245.52 ms
versus 232.69 ms. That change spans revisions, build options and machine
load. Only comparisons within each row below alternate the engines.

Times are median (range) in ms over five alternating trials per engine.
Scores are worst fractions of budget, Mirch then ngspice. The first six
pairs use ngspice reltol 0.00015 and the original Mirch controls. The last
four explore other controls. The [trial data](759dfbb.csv) retain each
timing, peak memory and accuracy, including failed settings.

| Pair | Mirch method | Mirch ms | ngspice ms | Scores |
|---|---|---:|---:|---:|
| generic | SDIRK2 | 193.20 (189.41–210.94) | 241.83 (238.68–261.27) | 0.387 / 0.804 |
| scalar | feed-rk4 | 61.17 (59.34–69.48) | 243.29 (242.10–253.19) | 0.0226 / 0.804 |
| auto | feed-replay | 62.26 (59.07–64.79) | 244.02 (243.46–250.88) | 0.00484 / 0.804 |
| auto_reuse | feed-replay | 55.25 (55.06–59.18) | 244.21 (242.07–252.34) | 0.00484 / 0.804 |
| feed_reuse | feed-replay | 57.44 (56.61–59.27) | 248.37 (246.23–252.33) | 0.00484 / 0.804 |
| generic_reuse | SDIRK2 | 194.54 (190.17–199.12) | 270.44 (247.00–285.77) | 0.387 / 0.804 |
| tuned | SDIRK2 | 141.01 (138.21–141.97) | 242.43 (238.47–243.88) | 0.595 / 0.884 |
| tuned_reuse | SDIRK2 | 144.43 (134.26–154.87) | 252.18 (243.32–265.89) | 0.595 / 0.884 |
| quick | SDIRK2 | 139.39 (134.91–148.87) | 266.49 (249.26–271.95) | 0.864 / 0.703 |
| replay_tuned | feed-replay | 90.51 (67.32–94.31) | 368.53 (319.61–393.65) | 0.00484 / 0.884 |

All 26,600 timed case results and the separate audits passed. The
reference refinement consumed 0.000767 of a budget. Automatic replay with
`--reuse` was 4.42× faster than its original paired ngspice run. Both
engines slowed down in the last pair despite unchanged Mirch controls.
The scalar and automatic ranges overlap. The data support no precise
ordering between those two methods.

The combined executable included BSIM4 and OSDI with default Makefile
flags, GCC 13.3, Python 3.12.3, one OpenMP thread and warm filesystem
caches on shared Linux x86-64 hardware. Executable SHA-256 prefixes were
`b34532a58330` for Mirch and `485112f15405` for ngspice 47. Peak worker
and child RSS across the repeated pairs were 84,992 and 20,224 KiB.
The parent reads the whole executable for hashing before spawning workers.

### Failure and refinement checks

The CSV also retains the initial accuracy screen without timings, three
failed pairs and single-run checks outside the timing comparison.
Replay a failed pair with
`CELL_REPEATS=1 run_cell_pair miss .02 .001 .0002 --generic`. The checker saves the report before
exiting with failure. It skips audits after a budget miss.

- On the rising 40 fF load, SDIRK2 at rtol 0.02 and atol 0.001 gave
  66.896 ps slew against 65.496 ± 1.327 ps, a score of 1.054.
  At 0.03 and 0.003 the score was 1.022. At 0.05 and 0.005 the falling
  load reached 1.749. The passing 0.04 and 0.004 result shows why a
  single tolerance sweep cannot establish a monotone error bound.
- ngspice at reltol 0.0002 reached 1.811 on the rising 40 fF slew.
  Settings 0.00017 and 0.00025 also failed. The passing fixed, tuned
  and quick pairs each passed an extra 65-width check, changing the
  interior widths while retaining both endpoints.
- With automatic dispatch, changing rtol and atol from 0.01 and 0.001
  to 0.001 and 1e−5 left all 262 transient grids and answers identical.
  Replay caps the tolerance factor at one. At 0.000316227766 and
  3.162e−6 every grid changed and the worst score fell to 0.00199.
  Check each report's `replay_grids` entries, which contain the ramp
  interval count and subsequent step in seconds. See the
  [grid rules](../../tests/feed/README.md) before treating a repeated
  calculation as evidence of convergence.

## Historical outcome at `0034538`

For this 266-case script, Mirch's opt-in `--feed` path took **56.80 ms** at the median, **4.14× faster** than ngspice's 235.04 ms. All 262 transient cases used the specialized solver and all four mirrors used the general operating point solver. The general transient solver was slightly slower than ngspice. Each comparison alternated the order of the two engines across five repetitions.

| Script | Engine | Median ms | Range ms | Worst fraction of budget | Peak worker / child KiB |
| --- | --- | ---: | --- | ---: | ---: |
| General | Mirch SDIRK2 | 238.62 | 237.30–246.54 | 0.285 | 31,612 / 19,968 |
| General | ngspice KLU | 234.44 | 233.05–236.02 | 0.804 | 31,356 / 19,968 |
| Specialized | Mirch feed RK4 | 56.80 | 55.85–59.69 | 0.023 | 30,820 / 19,968 |
| Specialized | ngspice KLU | 235.04 | 234.33–236.10 | 0.804 | 30,564 / 19,968 |

All 5,320 timed case results passed, as did the separate fresh-process checks. RK4 refinement consumed at most 0.00077 of a budget. This run used revision `0034538`, GCC 13.3 with the default Makefile flags, Python 3.12.3, ngspice 47 with KLU (binary SHA-256 beginning `485112f15405`), one OpenMP thread, and warm caches on shared Linux x86-64 hardware.

The controls were tuned separately. In exploratory runs ngspice with 10 ns maximum step and relative tolerance 0.0002 exceeded the slew budget. Reloading every deck and issuing individual measurement commands also increased ngspice latency. The comparison uses native `.measure` and consecutive parameter changes. Different output requirements or more aggressive reuse could change the ratio. Feedback, coupling, intrinsic device charge and process models fall outside this specialized comparison.
