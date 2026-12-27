# Sizing 100,000 inverter outputs

The [six-stage CMOS deck](../../examples/cell/chain.cir) has no gate
capacitance or coupling. Changing the last stage can only change that
stage and the supply current. Can the whole sweep cost little more than
evaluating a single inverter per row?

## Choose a path

For an interactive script, request individual answers in order.

```sh
printf 'base examples/cell/chain.cir\nwider - Mn6.w=1.08u Mp6.w=1.836u\nheavy - C6.c=40f\n' |
  out/mirch --feed --reuse --batch
```

Each row starts at the original parameter values. Look for
`stats.method = "feed-replay"`, `feed_computed` and `feed_reused`. A new
drive, grid or transistor can invalidate earlier work. The
[electrical contract](../../tests/feed/README.md) explains when this works
and how to check nearby designs.

For known sizing points the [C++ interface](../../src/feed_sweep.hpp)
accepts an output node index and rows of NMOS width, PMOS width and
grounded capacitance in SI units. Use one leaf with one explicit grounded
load. The example uses the first query of the supplied deck to locate x6.

```cpp
auto c = mirch::parse("examples/cell/chain.cir");
int output = c.queries.front().index;
std::vector<mirch::FeedSize> cases{{1e-6, 1.7e-6, 10e-15},
                                    {1.08e-6, 1.836e-6, 40e-15}};
mirch::FeedTable values;
mirch::Stats stats;
if (mirch::feed_sweep(c, output, cases, values, stats)) {
    auto second_t20 = values[c.queries.size()];
    // An empty optional indicates a missing event.
}
```

Values are in input row order, then query order. Units follow
`mirch::unit(query)`. Invalid sizes raise `E_SIZE`. False means the family
or query is unsupported and leaves output untouched. Use ordinary instance
overrides for those circuits. The vector path accepts initial and final
leaf samples and interior single-ended crossings. More detailed probes use
serial replay. The final rail, charge and original events stay fixed when
the request adds an intermediate sample, including on a branched forest.

The table solver groups points with compatible step caps, solves one
prefix per group and broadcasts each stored RK stage to 16 independent
output loads. GCC on Linux x86-64 builds AVX-512, AVX2 and native variants
with runtime selection. The portable implementation uses the same C++
expressions. Rows retire independently. Small groups and difficult tiles
can use serial replay. Remaining work includes copying all requested
measurements, handling different settling times and verifying trial states.

## Reproduce the comparison

Use Linux, a C++20 compiler, Make and Python 3.10+. Run from the project root.
The small comparison exercises all methods. The larger ones compare the
three specialized algorithms. Adding `generic` also times general SDIRK2.

```sh
bash bench/feed/build.sh
python3 bench/feed/measure.py --count 1000 --repeat 3 --output out/run1k
python3 bench/feed/measure.py --count 100000 --repeat 5 --output out/run100k --engines scalar replay table
python3 bench/feed/measure.py --count 100000 --repeat 3 --output out/load100k --sweep load --engines scalar replay table
```

The [native script](run.cpp) starts a fresh process per trial. The clock
includes loading the deck, generating every width and load, solving and
reading all ten binary doubles per row through a pipe. The Python parent
alternates order and scores outside the timer. Each output directory
contains raw rows in native double format, refined references and a JSON
summary with input and executable hashes, timing, errors and peak RSS.
Child RSS can include pages inherited from the Python launcher.

All widths span 0.9–1.1 times nominal. In the load sweep the capacitance
cycles through 10, 3 and 40 fF. Use the [cell budgets](../cell/README.md)
for delay, slew, energy and six final voltages. General SDIRK2 uses rtol
0.01 and atol 0.001. The specialized paths use the deck's 0.001 and 1e-5.

The [independent oracle](oracle.cpp) uses the Runge–Kutta 3/8 rule on
fixed 0.2 ps and 0.1 ps grids. It computes supply charge from capacitor
charge plus through-current. The known input launches at 1 ns, so the
initial idle interval has no current. Once the input to the last gate
falls below 0.1 V and all levels are crossed, that NMOS stays off. At
500 ps after launch the previous five gates are within 1e-10 V of their
rails. With the weakest PMOS and largest load the remaining 8.5 ns exceeds
72 time constants using the conservative 0.34 mA/V bound on current divided
by voltage drop. The final voltage and charge then follow from the target
rail. This argument is specific to the fixture. Refinement consumed at
most 0.00169 of a budget.

## Results

The measurement build was `a995347` on the development branch, with
the table implementation and harness integrated as `e59bd06` and
`b15026e`. GCC 13.3, default flags, one CPU thread, shared Linux x86-64
host. Entries show median milliseconds and the observed range.

| Script | General SDIRK2 | Scalar RK4 | Replay | Vector table |
| --- | ---: | ---: | ---: | ---: |
| 1,000 widths, 3 trials | 721.35 (703.90–726.38) | 8.97 (8.90–15.83) | 2.79 (2.20–2.93) | 1.60 (1.50–1.70) |
| 100,000 widths, 5 trials | — | 743.99 (729–760) | 118.47 (116.52–120.51) | 46.61 (44.57–48.76) |
| 100,000 widths with varying load, 3 trials | — | 1442.13 (1436–1451) | 160.23 (159.03–161.64) | 53.87 (52.47–55.86) |

All measured rows passed. Worst normalized errors were 0.137 for general,
0.0227 for scalar and below 0.00266 for replay and table. Replay and table
emitted byte-identical rows in both large sweeps. Maximum reported child
RSS across methods was 27,136, 56,236 and 57,112 KiB respectively. A
separate single 100,000-width general run took 105.7 s and passed with
a worst score of 0.137. Shared-host contention and a single trial prevent
a reliable ratio for that point.

The large width table was 2.54 times faster than serial replay, or
about 2.15 million cases per second for this particular C++ script. The
[266-case Python script](../cell/README.md) also changes stage count and
polarity, tests a mirror and parses JSON. Use its own clock for comparisons
to ngspice. Add `--reuse` alongside `--feed` for replay and isolated
one-row audits. All 266 cases passed that audit with a maximum score below
0.00485. The table and Python timings answer different questions.
