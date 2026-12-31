# Run a SPICE parameter or temperature sweep

How far does a loaded divider drift when it gets hot?
[Try the circuit](../tests/step/divider.cir) with two load resistances
and three ambient temperatures.

```sh
out/mirch step tests/step/divider.cir
out/mirch step tests/step/divider.cir --json V1.dc=2.5
out/mirch run tests/step/divider.cir Rload=1k temp=75
```

The last command replays one point at the original 1 V drive. The lower
resistor increases by 0.1% per degree above 25 °C. At 75 °C it is 1050 Ω,
so the expected tap voltage is 1050/2050 V, about 0.512195 V.

## Declare the axes

```text
.step param Rload list 1k 10k
.step temp -25 75 50
```

* Put declarations at the top level of the root [SPICE deck](native.md).
  Use one analysis. An inner `.ac` or `.dc` sweep stays together in each
  answer. For an inherited deck with a title, `--legacy` skips the first
  line and selects legacy number suffixes.
* Write `list` followed by numeric literals in the order you want,
  including repeats. Or give start, stop and signed increment. Like
  `.dc`, Mirch includes the stop, shortening the last interval if needed.
  Linear grids accept up to 1024 significant digits per literal.
  Interior coordinates use the written decimal start and increment,
  including scale prefixes. Mirch rounds each coordinate once to binary64.
  For example, `.step param skew -.3 .3 .1` selects the zero arm of
  `.if (skew == 0)` at the fourth case, just like an explicit list.
  The first axis varies fastest. The limit is eight axes and 100,000
  combinations. Expressions in the axis values, logarithmic grids and
  stepping a device directly are unsupported. To step a voltage, put
  `{drive}` on the source and declare `.step param drive list 1 1.2`.
* A parameter name starts with a letter or underscore and continues with
  letters, digits or underscores. The name is case insensitive. It can
  stand alone or override a top-level `.param`. A malformed original
  definition still fails. A local parameter can shadow a global one.
* `.step temp` binds `temp` and sets ambient temperature in °C. It uses
  the same device checks as `.temp`. Remove conflicting `.temp`,
  `.options temp` and `.param temp` definitions.
  `.step param temp` alone varies an ordinary parameter.
* Pass other fixed edits on the command line. Use `--ask` for another
  measurement or `--seed N` for the same statistical draw at each point.
  Add `--sampling ngspice47` for [per-use distributions](native.md#choosing-the-sampling-scope).
  A single `run`, `check` or `inspect` accepts any explicit values for
  all axes, including points between samples. Omitting one is an error.

## Read the results

`mirch step` is a Python host over a single [solver stream](stream.md).
It freezes the source files once and reuses eligible bindings and patches.
Each case starts from its declared initial conditions. A previous solve
cannot choose the next case's operating point or transient history.

`--json` emits one line per combination. Each line has a one-based
`case` string, a `step` object of coordinate names and numeric values,
and the usual solver reply. `--record` includes source hashes and exact
overrides for bound cases. The recorded path `-` denotes the frozen files.
Replay using the original path and `record.request.overrides` with the
same dialect, seed and added measurements.

An invalid point, failed solve or incomplete measurement keeps its place
in the sequence and causes a nonzero exit after the remaining cases.
Check both the exit status and each case's `status`. A bad plan produces
a diagnostic on stderr before any cases. With `--json` or `--record`,
a rejected plan also returns one line with `case` set to `"plan"`,
`solve` set to `"not_run"`, an `error` object and no `step` coordinates.
Command-line errors and rejected model loads precede the plan. Their JSON
row has `case` set to `"default"`, `status` set to `"invalid"` and fields
`error.code` and `error.message`. Supply at most one `--threads N` to
override `MIRCH_THREADS` for the sweep. A transport or internal error can
stop a run early.

### Check the crossover at each bias

The [amplifier](../tests/step/bandwidth.cir) has low-frequency gain
`gm × 10 kΩ` and one pole at `1/(2π × 10 kΩ × cc)`.
Try `out/mirch step tests/step/bandwidth.cir`. With 2 mS and 1 nF the
gain falls through unity near 318 kHz at −87.13°. Doubling the capacitor
halves the crossover frequency. At 50 µS even the DC gain is only 0.5.
Those two cases report `no_crossing_in_window`, so the command exits
nonzero after reporting all six cases.

The terminal shows the [band measurements](measure.md#measure-a-frequency-response)
and their interpolation brackets. Add `--ask 'trace vm(out)'` to see the
response at each sampled frequency as well. In JSON read reductions from
`results` and the sampled trace from each entry in `sweep.points`.
Use [mirch plot](plot.md#bode-plots-and-families-of-curves) on the JSONL
file to overlay the responses or compare a scalar across one step axis.

## Schedule your own cases

```sh
out/mirch --stream --reuse <<'CASES'
plan tests/step/divider.cir --step-plan
hot - rload=1k temp=75
other - rload=10k temp=-25
CASES
```

The first row opens the deck without solving. Its `axes` array lists
`name`, `kind` (`param` or `temp`) and `values` in declaration order.
Subsequent rows can select any coordinates from the same frozen sources.
The caller decides what to run and when to stop.
