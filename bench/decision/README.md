# Which change is worth making?

A change can pass every individual measurement budget and still reverse a
ranking. Compare two loads on a [six-inverter chain](../../examples/cell/chain.cir).
From the repository root, run

```sh
make
out/mirch compare examples/cell/chain.cir --vary C6.c 10.185f 10.186f \
  --minimize t50 0.2fs --energy charge Vdd 1aJ
```

The question is whether one load cuts **both** midpoint time by more than
0.2 fs and supply energy by more than 1 aJ. The smaller load wins for
these synthetic models. Add `--model t50 1fs` to allow 1 fs of model uncertainty
in each design. Then a 1.24 fs nominal improvement cannot settle the choice.
The [design note](judgment.md) discusses which margins to use, why two
methods can disagree and what evidence would change the recommendation.

If the receiver threshold itself is in question,
[find every voltage interval where the winner changes](threshold.md).
This analysis accepts pairs of saved traces from any simulator.

## Asking about your own circuit

Supply alternatives and a goal, or compare crossings with `--earlier`.
Without comparison options the input is a [JSON plan](#explicit-refinement-plans).
`--json` controls output and `--experiment` selects the experiment.

- Use `--vary FIELD VALUE1 VALUE2 ...` to sweep one field. For a group of
  edits, use `--b Mn6.w=1.1u Mp6.w=1.87u` to compare against the unchanged
  deck. Optionally supply the first design with `--a NAME=VALUE ...`.
  Edits use the deck's spelling. For example, 1 nF is `1n` in the
  [native format](../../docs/native.md) and `1nF` in checked `.mi` input.
- Pick one or more `--minimize MEASUREMENT MARGIN` or
  `--maximize MEASUREMENT MARGIN` goals. The margin **requires a unit**
  matching the result. For example, `0.2fs`, `1mV` and `1aC` express the
  smallest differences worth pursuing. A missing or wrong unit is an error.
- `--energy charge Vdd 1aJ` minimizes delivered energy. The checker verifies
  that `charge` integrates `i(Vdd)` and that Vdd is an independent DC source
  in every case. It multiplies by the negative of the actual signed source
  voltage, including after edits. Use `--model Vdd.energy 1aJ` to supply an
  uncertainty per design. A varying supply needs a different power integral.
- `--earlier tx ty 0.1fs` compares two named crossings of one circuit.
  The comparison shows signal, direction, ordinal, threshold and observation
  window. Ensure these describe the physical event you intend to compare.
- Add `--json` for scripts. The report includes the full per-level values,
  methods, proposed controls, probe definitions and signed gains. For JSON,
  a positive gain favors the case named by `against`. Human summaries present
  the edit relative to the earlier entry in request order.

The deck form inspects each design and starts with the tightest requested
transient controls among them. The stop time bounds an unlimited maximum
step. Each subsequent level halves the step cap and divides `rtol` and
`atol` by √10. The search takes at least three observations per valid case.
It can stop when a winner is separated, or when both members of a pair
have a clear tie, tradeoff or model overlap. It allows up to nine levels
and reports any failed solve. Choose an explicit plan to change the controls.
Direct comparisons use [one inspection stream](../../docs/stream.md#inspect-before-solving)
for all edits. The driver requests `--experiment-only` to check observations,
controls and supply voltages without transferring the entire netlist for
each edit. JSON plans skip this inspection step.

Select an experiment and extend its measurements without editing the circuit.

```sh
out/mirch compare tests/mi_experiment/filter.mi --experiment charge \
  --vary dut.c 1nF 2nF --minimize half 1ns \
  --ask 'joules = delivered(drive, charge_in)' --minimize joules 1pJ
```

Here 2 nF delays the midpoint by 693.15 ns and draws 154.82 pJ more during
the first microsecond. Use repeated `--ask` arguments in either deck syntax.
Every inspection and solve receives the same requests. Checked inputs use
case-sensitive names and unit-bearing controls. Add `--reuse` to share work
across requests.
Use `--mi` to select checked input for a file without the extension. A change
to a threshold or observation window blocks the direct form. For example,
varying `supply` here changes the `supply/2` threshold. Use an explicit plan
if a change of measurement is deliberate.

### What if one instance stayed on the old corner?

The [two loads](../../tests/decision/corners/board.mi) draw current from a
1 V ramp. Compare when each design starts drawing 40–60 µA and stays in
that band until 15 ns. The measured supply current is negative.

```sh
deck=tests/decision/corners/board.mi
out/mirch compare "$deck" --minimize ready 1ps --b right.process.section=ss
out/mirch compare "$deck" --minimize ready 1ps --b right.process.section=ss left.process.section=ss
```

The first edit leaves the left device at TT and delays entry by about
472 ps. The second makes 40 µA unreachable. At the end of the ramp,
each diode-connected MOS draws 100 µA/V² × (1 V − Vth)². Thresholds of
0.5 V and 0.6 V give 25 µA and 16 µA. Together they draw 41 µA in the
mixed case and only 32 µA at uniform SS.

Deck comparisons show the resolved model sections. The mixed label
means that aliases of identical library text selected different sections.
Such a choice can be intentional. Check `model_imports` in `--json`
for each case's model paths, section names and library hashes.

Two identical library files can select TT yet load different models.
Suppose both include `"cards/select.inc"` and each selector includes
`"../leaf.inc"`. Relative paths start from each referring file, even
when both top-level names are hardlinks to one file. The
[regression](../../tests/decision/check.py) changes one leaf threshold
from 0.5 V to 0.55 V. Entry into the current band moves by about 243 ps
while both section names and top-level hashes stay the same.

For each import with nested files, `includes` gives their paths and
SHA-256 hashes in read order. If two aliases with identical top-level
bytes and section select different sequences of included bytes, the
summary names the aliases. The change can be intentional or even just a
comment. It does not disqualify a design.

A [split ASAP7 path](../../examples/python/corners.md) illustrates how
this can change whether a receiver sees a pulse at all. If your question
requires a pulse, ask for the crossing too. A signal that never left
the band already satisfies `settled` at the start of the window.

### Process examples

Try a process example after [generating the SKY130 fixtures](../pdk/README.md#which-load-fits-a-200-ps-delay-target).

```sh
out/mirch-bsim4 compare "$cache/examples/nand-limit.cir" --vary Cload.c 8f 16f \
  --minimize t50 1ps --energy charge Vdd 1fJ
```

At that single corner, the 8 fF load crossed about 93.26 ps earlier and
used 23.17 fJ less. The PDK study checks a separate question with
`tools.decision.worst_limit`, whether all 108 conditions pass a delay target.

With a combined compact-model build, specify the trusted OSDI dependency
once on the command line. It applies to inspection and every solve. A plan
or deck cannot request loading executable code. A packaged launcher that
supplies the library already needs no additional flag.

```sh
out/mirch-models compare models/osdi/inverter.cir --vary Cload.c 1f 2f \
  --minimize fall_time 0.2ps --energy charge Vdd 1aJ --osdi "$library"
```

## When a file changes during comparison

An editor or generator can replace a deck between inspection and a solve.
Consider [one discharged RC load](../../tests/decision/revisions.mi).
In 50 µs the source delivers almost C × V².

```sh
out/mirch compare tests/decision/revisions.mi \
  --b drive.value=.95V store.value=1.2nF --energy q drive 1pJ
out/mirch compare tests/decision/revisions.mi --a rail=450mV load=3nF \
  --b drive.value=.95V store.value=1.2nF --energy q drive 1pJ
```

Both versions prefer A. Its energy falls from 1 nJ to about 0.6075 nJ.
B takes 1.083 nJ both times. Multiply the first version's 1 V by the
second version's 1.35 nC and the resulting 1.35 nJ makes B look better.
Every numerical refinement can agree on the wrong choice.

`compare` checks the [source fingerprints](../../docs/stream.md#pass-a-run-to-another-engineer)
of each inspection and solve. This requires the OpenSSL 3 runtime.
If a source path supplies different bytes, the comparison exits 2.
With `--json`, look for `status=invalid` and a null winner. Repeat the run
with stable inputs. The [regression](../../tests/decision/check.py) also
changes a nested include and restores it before the caller sees the reply.

The check ignores `./` components and redundant separators inside absolute
paths. It retains `..` because a preceding symlink can change its meaning.
Hardlinks, symlinks and other distinct names for a file can evade the
check. It cannot detect a set of mixed revisions already present at
first read. Keep the executable and trusted modules fixed. To archive
inputs and replay individual cases, use the [study runner](../../tools/study.md).

## How narrow can the driver be?

Choose a width to save energy subject to an arrival deadline. Here t50 is the
absolute crossing time. Subtracting the 1.05 ns input midpoint gives a delay
budget of 120 ps.

```sh
out/mirch compare examples/cell/chain.cir --vary Mp6.w 1.5u 2u 3u 4u \
  --at-most t50 1.17ns --energy charge Vdd 1aJ
```

At 1.5 and 2 µm the driver misses the deadline. Both wider options pass.
The 3 µm driver has about 1.07 ps of headroom and delivers about 40 aJ less
supply energy than 4 µm in this model. Adding `--model t50 2ps` makes the
result inconclusive. The 3 µm driver might miss timing. If it meets timing,
its energy advantage would change which width to choose.

Use `--at-most` for a maximum or `--at-least` for a minimum such as a
required quiet voltage. The full estimated interval including model allowance
must fit each limit. A failing design drops out. A borderline design can
still challenge a feasible candidate but cannot win or eliminate another.
If every candidate fails, the tool reports `infeasible`. The JSON `checks`
include each limit's signed headroom after allowances. Positive headroom
means slack. A negative value may indicate either a failure or uncertainty,
so check the status.

### When two simulators agree on the wrong side

Tighten the deadline to 1.16892894 ns. This deliberately places it within
one femtosecond of the 3 µm driver's crossing. Compare signed slack,
deadline minus t50. Positive values meet timing.

| Mirch or ngspice 47 KLU | Slack for 3 µm |
|---|---:|
| Mirch replay, first grid | −84.1450 as |
| ngspice, maximum step 100 fs | −84.3874 as |
| ngspice, 50 fs | +44.8982 as |
| ngspice, 25 fs | +76.4782 as |
| ngspice, 12.5 fs | +84.6698 as |
| ngspice, 6.25 fs | +86.6951 as |
| Mirch SDIRK2, ninth grid | +87.1636 as |

The first two results differ by only 0.2424 as. Both would reject the
lower-energy driver. Refinement flips the sign on both simulators. The
deadline is adversarial. This test says nothing about whether the device
model predicts hardware within attoseconds. The Python replay uses
[ngspice 47](../../docs/references.md).

```sh
out/mirch compare examples/cell/chain.cir --vary Mp6.w 3u 4u \
  --at-most t50 1.16892894ns --energy charge Vdd 1aJ
python3 bench/decision/deadline.py --show --report out/deadline.json \
  --ngspice out/references/bin/ngspice-47
```

The table used the solver at `a1a55b3`. The checker requires the generic
path to recover the 3 µm choice and permits automatic selection to withhold
a recommendation if the remaining uncertainty is too large. The
`crossed_limit` field records when the estimates straddle a limit at
different levels, even if the last levels settle the decision.

## Explicit refinement plans

```sh
out/mirch compare bench/decision/chain.json --explain
out/mirch compare bench/decision/chain.json --all > out/decision.json
```

The [example plan](chain.json) adds a 40 fF alternative and starts with a
deliberately coarse solve. The 1.05 ns input midpoint is identical across
cases and cancels in the time difference. In a plan, `factor` is a
user-supplied conversion. The example assumes a fixed +1.8 V source and
integrated current entering its first terminal.

Use a JSON file or pass `-` and write JSON to stdin. Use unique keys.
All numeric thresholds and step limits are SI values. The plan contains

- A `deck` path relative to the plan (or the current directory for stdin).
  A case can specify a different deck, including a topology change. Each
  deck must describe a transient in the native or checked `.mi` format.
  Paths may contain spaces. Overrides must be single tokens. Flags such as
  `--experiment` and `--ask` apply to every case in the plan.
- At least two named `cases`, each with optional `deck` and `set` keys.
  Use `{}` for unchanged settings and `{"set":{"C6.c":"10.2f"}}` to change
  one component. Values can be JSON numbers or strings in Mirch notation.
- Named `goals`. Each requires the original measured `unit`, a `prefer`
  direction (`min` or `max`) and a nonnegative `margin`. The measurement
  name defaults to the goal name. Override it with `probe`, either a name
  or an object mapping **every** case to its measurement. An optional
  `factor` converts units or changes sign. Give one scalar or a value per
  case as above. Declare the resulting
  `output_unit` and express the margin in those units.
  A feasibility limit replaces both `prefer` and `margin` with `at_most`
  or `at_least`, for example `"t50": {"unit":"s", "at_most":1.17e-9}`.
  Supply at least one objective in addition to any limits.
- Optionally set `model` on a goal for **absolute uncertainty per design**
  in output units. For example, `"model": 1e-15` on `t50` allows a 2 fs
  shift of the difference. The tool then withholds a selection in this
  example. Omitting it conditions the comparison on the supplied models.
  There is no automatic allowance for process variation or model error.
- At least three `levels` of positive, strictly decreasing `rtol`, `atol`
  and `maxstep` in seconds. Each level overrides those transient controls.
  Keep stimuli, initial conditions, models and observation windows fixed
  across refinement. Use equivalent measurement definitions across designs.

Without `--explain`, stdout is one JSON object with settings, estimates,
per-level values and methods, the number of solves, surviving case names
and comparisons. A positive gain favors the case named by `against`.
Exit 0 means one `preferred` case. Exit 1 means `inconclusive` including
ties and tradeoffs, or `infeasible` if all designs failed a limit.
Exit 2 indicates invalid input, execution failure or
an `unavailable` comparison. A missing event or failed solve blocks the
selection and retains its case status. Other valid cases are still evaluated.
With `--json`, invalid requests return `status=invalid`, a null winner and
an `error` object. Read the diagnostic from `error.message` and the category
from `error.code`. Earlier versions returned the message directly in `error`.

Use `--mirch FILE` to choose the executable. A single `--threads N` overrides
`MIRCH_THREADS` for inspection and every solve. Optional `--feed`, `--fold`,
`--logic`, `--memory`, `--extract` or `--generic` apply to the entire study.
Refinement rounds share one solver process. Each request names its deck
and checks the source files again. Use `--reuse` to retain eligible work
across cases and rounds. Check the recorded methods for fallback.
The solver must flush each [stream reply](../../docs/stream.md#line-protocol)
before waiting for the next round. A missing or stale reply, a timeout
or an unexpected final exit status invalidates the comparison.

## Which edge arrived first?

The [race plan](race.json) names two alternatives X and Y on the same deck.
Its goal requests `tx` for X and `ty` for Y. Identical deck and override
requests share one solve at each level. Both probes see the same accepted
solution, while the drift estimate still covers each arrival separately.

```sh
out/mirch compare tests/logic/race.cir --earlier tx ty 0.1fs
out/mirch compare bench/decision/race.json --logic --race tx,ty --explain
```

The second command requests local refinement of both [inverter paths](../../tests/logic/race.cir)
in addition to the four levels in the plan. At revision `70d297c`, X arrived
0.99947 fs before Y, with 0.00468 fs numerical allowance and a 0.1 fs
margin. A 0.1 ps step cap instead of the final 0.2 ps cap exhausted the
default million-step limit across groups. The tool returned `unavailable`
and withheld the winner. The logic solver has since gained a way
to skip inactive tails. Both results above describe the specified revision.

## How selective refinement works

Tightening tolerances can produce exactly the same time grid. For example,
at revision `0fa745d` the 3 µm driver used the same 199 steps at each of the
first three levels. Its reported time exceeded 1.16892894 ns, while a
refined solution was about 88 attoseconds below this deadline. Counting
the three copies as evidence would have selected the wrong driver.

A different total step count can also hide the *same* interpolation.
Try a [precharged monitor](../../tests/decision/monitor.cir) through its
ideal unity buffer.

```sh
out/mirch compare tests/decision/monitor.cir --a C1.c=1n \
  --b C1.c=2n bias=1.00000004 --maximize target 5nV --at-least tail .9V
```

The first 500 ns deposit 0.2 fC, the area of the 800 pA triangular
current pulse up to its zero crossing. A gains 200 nV. B gains 100 nV
on top of its 40 nV head start. **A should lead by 60 nV.** At `ed1f290`
the first four solves per design took 5, 5, 7 and 11 steps. Every one drew
a chord from 0 to 1 µs, completely missing the peak. The comparison
preferred B by 40 nV. At `3c3710b` the same command finds A ahead by
59.939 nV in 16 solves. The [regression](../../tests/decision/check.py)
also fixes a four-level budget and requires `inconclusive` even though
the 34 µs tail constraint already has three distinct brackets.

Add `--json` to inspect the following evidence.

* Each history item can report [sampling](../../docs/stream.md) per goal.
  A point or edge retains its interpolation bracket. A minimum or maximum
  retains the winning segment. An integral counts contributing segments.
  A repeated bracket or count contributes once. A time-zero reading or
  instantaneous jump needs no interpolation and counts at each level.
* `goal_levels` gives the retained zero-based indices per design and goal.
  For two sampled inputs, such as the two edges of a delay, it shows the
  input with fewer distinct levels. `effective_levels` shows the limiting
  goal per design. Every goal needs three levels. A short plan can end
  inconclusively. Tighten the initial step cap to challenge a frozen bracket.
* The tool retains the last use of each reported feed grid. The analytical
  single-pole `exact-rc` and `pulse-rc` formulas have no time grid. Their
  repeated evaluations check consistency across requested controls and
  carry a floating-point floor. If tighter controls force a switch to
  sampled integration, the adjacent analytical levels still count. The
  allowance includes the change across that switch like any other change.
  When automatic dispatch starts with a passive RC forest or mesh
  (direct or projected modes), subsequent rounds solve the original
  network with BDF. Three distinct sampled refinements are still
  required. Repeating the same modal projection would test no new grid.
  Older SDIRK2 builds without local sampling
  data need a change of value. Other methods without explicit grids use
  method, step count and the individual goal value as a heuristic.

For each goal in each design the numerical allowance is twice the larger
of the last two absolute changes, plus 16 units in the last place of the
newest value. Equal readings on sampled paths do not retire earlier drift.
When local sampling records repeat, keep the larger allowance from the
complete history and from the distinct local records. A different bracket
can still be too coarse. Window segment counts can also change far from
the part of an integral that matters most.

For example, [an ideal inductor](../../tests/decision/launch.cir) carries a
ramp of 1 A per 100 µs. One picosecond after launch the voltage is
`Voff + L × 10,000 A/s`, or 1 mV for A and 2 mV for B.

```sh
out/mirch compare tests/decision/launch.cir \
  --a L1.l=50n Voff.dc=500u --b L1.l=200n Voff.dc=0 --minimize launch 20uV
```

At solver revision `d7363aa`, step counts rose from 25 to 29 to 38 without
changing estimates of 550 µV and 200 µV. Interpolation had smoothed a
physical jump. Retaining drift through that plateau avoided choosing B
before the correct ordering appeared on refinement.

Compare both designs' allowances separately so that error
cancellation in the difference cannot make it look stable. A design must
beat another on **every** objective by more than the two allowances, the two
model uncertainties and the declared margin. This strict rule can leave
several plausible choices even when one objective is clearly better.

Run at least three levels for every case, then refine the surviving designs.
Reconsider every previous exclusion each round using the latest estimates.
In explicit plans a sole leader faces a final challenge from the rival with the best optimistic
estimate for each goal. Those challengers also run through the finest level.
For one or two goals, sorting and a sweep find witnesses in O(N log N) per
round. More goals can require quadratic work. `--all` runs every case
through the finest level as a check on early exclusion.

**The numerical allowances are empirical.** A missed pulse, an incorrect
model or a persistent discretization bias could evade every level, including
`--all`. For a consequential decision, vary the integration method, inspect
the active edges, include realistic uncertainty and cross-check independently.

## A reversal hidden inside passing scalar budgets

Change C6 from 10.185 fF to 10.186 fF in the six-stage inverter chain.
A negative change below means the larger load appeared better. The first
run gave the wrong sign for both engineering questions even though its
worst error used only 10.06% of a [cell measurement budget](../cell/README.md).

| Solver and resolution | Change in t50 (fs) | Change in energy (aJ) |
| --- | ---: | ---: |
| Mirch SDIRK2, first level | −2.584236 | −0.412462 |
| Mirch SDIRK2, sixth level | +1.240516 | +3.231995 |
| Independent RK4, 50 fs step | +1.240648 | +3.231995 |
| Independent RK4, 25 fs step | +1.240358 | +3.231995 |
| ngspice 47 KLU, 100 fs maximum step | +1.241233 | +3.232000 |
| ngspice 47 KLU, 50 fs maximum step | +1.240066 | +3.231993 |

The decision tool refined both close alternatives through level six and
stopped checking the 40 fF alternative after level three. It chose 10.185 fF
after 15 solves instead of 18. Its numerical allowances on the differences
were 0.089 fs and 0.141 aJ. Supply energy assumes a fixed ideal 1.8 V source.

The table used Mirch `b200923`, the default Makefile with GCC 13.3, and
[the independent cell models](../cell/README.md). Reproduce with a C++20
compiler and [ngspice 47](../../docs/references.md). The check requires
the refined decision and both
independent grids to agree with 25 fs RK4 within 0.005 fs and 0.001 aJ
on the changes. Improving the coarse solver would also be a success, so
the check prints its observed change without requiring it to be wrong.

```sh
python3 bench/decision/verify.py --generic --show --report out/decision-check.json \
  --ngspice out/references/bin/ngspice-47
```

## A physical check on both signs

For this card, write the last stage as `C dv/dt = Ip − In`, with both channel
currents positive in their conducting direction. The gate is driven by the
same first five stages in both cases. With these nonnegative channel-length
modulation coefficients and fixed bodies and rails, increasing the output
voltage reduces or leaves unchanged the PMOS current Ip and increases or
leaves unchanged the NMOS current In. A falling input increases Ip − In at
every fixed output voltage. Starting at equilibrium, this gives a monotone
rising output. The reversed argument applies stage by stage to the preceding
inverters.

Let subscripts L and S denote larger and smaller capacitance. The smaller
capacitor's rising solution satisfies `dvS/dt ≥ (Ip − In)(t,vS)/CL`.
Consequently vL cannot overtake vS from identical initial voltages. The
larger load cannot cross 0.9 V earlier. Also IpL ≥ IpS pointwise, and the
upstream currents cancel, so the larger load cannot save supply energy.
Integrating the last node's current balance from zero volts up to any stop
time T also gives an upper bound.

```text
ΔE = Vdd [CL vL(T) − CS vS(T) + ∫(InL − InS) dt]
   ≤ Vdd (CL − CS) vS(T)
   ≤ Vdd² (CL − CS) = 3.24 aJ
```

Thus the coarse −0.412462 aJ is physically impossible even without a second
solver. The refined +3.231995 aJ passes a necessary check. Coupling charge,
rail motion or an edited gate load could invalidate this argument. It
gives no guarantee for a process card with those effects.

## When early exclusion saves work

The [scaling trial](scale.py) shuffles the close pair with alternative final
loads of 12.5–40 fF and width factors of 0.9–1.1. The tied population instead
puts the additional loads within 0.00005 fF of the lighter alternative.
Each run includes a fresh Python driver, input generation, subprocesses,
result serialization and consumption. The checker requires every common
measurement and surviving case to match exhaustive replay. That checks
the search procedure. Both searches can share solver errors.

| Population and method | Selective median ms [range] | All levels median ms [range] | Selective / exhaustive solves |
| --- | ---: | ---: | ---: |
| 32 SDIRK2 | 1,281 [1,255–1,424] | 17,677 [17,104–18,346] | 102 / 192 |
| 1,024 feed RK4 | 317 [307–337] | 868 [848–913] | 3,078 / 6,144 |
| 256 tied, feed RK4 | 210 [208–219] | 210 [209–223] | 1,536 / 1,536 |

Only two candidates needed the final three levels in the first two groups.
The tied population returned no winner, with 255 alternatives still plausible.
No selection was lost on replay. The trials used simulator revision `70d297c`,
decision tool `65e3758`, GCC 13.3 default flags, Python 3.12.3 and warm caches
on a shared Ryzen 9 7950X. Linux child peak RSS stayed below 28,000 KiB and
the worker peaked at 45,568 KiB including inherited pages.

```sh
python3 bench/decision/scale.py --size 32 --repeat 3 --report out/scale-32.jsonl
python3 bench/decision/scale.py --feed --size 1024 --repeat 5 --report out/scale-1024.jsonl
python3 bench/decision/scale.py --feed --size 256 --tied --repeat 5 --report out/scale-tie.jsonl
```

## When inspection costs more than simulation

Consider a thousand-ohm driver with 10,000 leakage paths in parallel.
Their combined resistance is 100 MΩ. The capacitor sees 999.990 Ω and
charges toward 0.999990 V. For 1 pF that puts the first 0.5 V crossing
at 693.150 ps. With a fixed observation window the smaller capacitor
draws less charge because the output is higher at every positive time.

```sh
python3 - <<'PY' > out/shunts.cir
print("V1 in 0 1\nR1 in out 1k\nC1 out 0 1p ic=0")
for i in range(10000):
    print(f"R{i+2} out 0 1e12")
print(".tran to=8n init=given\n.measure when v(out) rise=1 level=0.5\n.measure q i(V1) integral")
PY
out/mirch compare out/shunts.cir --vary C1.c $(seq -f '%gf' 1000 100 2500) \
  --minimize when 1ps --energy q V1 1aJ --reuse --json
```

All three versions below preferred 1 pF, returned 693.150 ps and 0.999725 pJ
for that load, and agreed exactly on the full comparison JSON. These are
local medians of four interleaved runs after warmup, from launching the CLI
through decoding that JSON. The deck already existed on disk.

| Work for 16 inspections and 48 solves | Time |
| --- | ---: |
| Full netlist inspection stream | 529 ms |
| Request only the experiment and supply voltages | 274 ms |
| Also patch native transient controls with the device edits | 69 ms |

The full inspections sent 17.3 MB. The experiment view sent about 11 kB.
The exact RC method makes the physical calculation unusually cheap here.
A circuit dominated by transistor evaluation may see little change.
