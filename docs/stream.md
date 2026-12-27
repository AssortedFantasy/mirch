# Ask questions from a script

Keep loops, conditionals and design choices in the calling language. Mirch
accepts one case per line and flushes a JSON answer before reading the next
one. You can use the answer to decide what to ask next. To preserve
source bytes and resume interrupted runs, see the [study runner](../tools/study.md).

## Change one width and return to the original

```sh
out/mirch --stream --reuse --ask 'start v(x0) rise=1 level=.9' <<'CASES'
base examples/cell/chain.cir
wide - Mn6.w=1.1u Mp6.w=1.87u --ask "most_negative i(Vdd) min"
undo -
CASES
```

All three cases measure the input edge `start` in addition to the measurements
in the [circuit](../examples/cell/chain.cir). Only `wide` changes the final stage
and measures the most negative supply current. The source delivers current
when `i(Vdd)` is negative. Neither the edits nor the extra question carry over
to `undo`.

A different probe can change the solution method. Even within SDIRK2,
a new differential voltage can change the accepted steps. Request the same
measurements on both designs before interpreting a close difference. For a
case where selecting the wrong pulse reverses the sizing decision, see
[Which transition changed?](../bench/session/which_transition.md).

## Use a checked experiment

```sh
out/mirch --stream --reuse --experiment charge \
    --ask 'early = at(step.v(out), 2us)' <<'CASES'
base tests/mi_experiment/filter.mi
slow - dut.r=2kOhm --ask "late = at(step.v(out), 4us)"
CASES
```

The [filter](../tests/mi_experiment/filter.mi) starts discharged. Doubling both
its resistance and the observation time gives the same voltage, about 865 mV.
Use checked expressions for a `.mi` file and native measurement bodies for a
`.cir` file. An experiment on the command line supplies the default. A row can
select another experiment and supply its own observations.

```sh
out/mirch --stream --reuse --experiment charge <<'CASES'
step examples/filter.mi
corner - --experiment bandwidth dut.c=3nF --ask "real_part = real(tone.v(out))"
repeat -
CASES
```

The middle case measures the same frozen circuit under AC drive. The last
case restores the original charge experiment, its controls and observations.

For a [sectioned model library](pdk.md#run-one-design-at-several-corners),
`process.section=ss` changes the active section of a namespace called
`process`. Under `--reuse` a frozen `-` can select another section from
captured bytes. If that section needs an include that the original
selection never opened, `E_SNAPSHOT` asks for a live path. Mirch will
not mix new files into the frozen request. With `--record`, read
`record.experiment.model_imports` to identify the effective selection.

## Sweep geometry through a model family

Use the same frozen design and vary a width or length, for example
`dut.n.w=650nm` in a checked file or `Mn.w=650n` in a native deck.
The session retains validated model declarations and their geometry
index. Every geometry edit still goes through bin selection. A native
parameter used in a card can also change. A changed card input rebuilds
the table, including unused cards, before the binding can succeed.

Both dialects retain up to 32 BSIM4 device setups in one session. A hit
requires the same revision, polarity, card values, temperature, geometry,
instance parameters and execution lane. A changed width can miss even
within the same bin. A return to an earlier width can hit. The circuit
still gets a new solve. Naming a file checks the entire snapshot against
disk, including model libraries and nested includes. Use `-` to explicitly
continue with the frozen inputs.

A new or edited checked circuit can share an imported library only at the
same lexical path after every file in that library compares byte for byte
with the loaded version. The new program owns its own namespace, circuit,
device setups and observations. An unreadable replacement invalidates the
snapshot. A native replacement reads the entire new deck. Compare the
[SKY130 width edits and topology change](../bench/session/sizing.md).

## Sweep a frequency

Keep the point selection in the caller. For example, refine a bracket around
a measured pole or request a few spot frequencies in any order.

```sh
out/mirch --stream --reuse --experiment response <<'CASES'
low tests/mi_experiment/filter.mi tone.freq=10kHz
high - tone.freq=1MHz
changed - tone.freq=1MHz dut.c=2nF
next - tone.freq=10kHz dut.c=2nF
undo - tone.freq=10kHz
CASES
```

`ac.freq` also works in both dialects. Use `ac.freq=1MHz` for a checked file
and `ac.freq=1Meg` for a native deck. A native deck can instead declare
`.param f=1` and `.ac freq={f}`, then receive `f=1Meg`. The shortcut for
`f` requires a literal default and no other uses.

With automatic or generic AC, the general solver keeps one bias linearization
and matrix pattern for the current binding. Each point still forms and solves
its frequency-dependent system and checks the residual. Line and cascade
coefficients and passive port responses depend on frequency too. Changed
pivots can cause roundoff differences from a fresh process. The next point
reuses work only for the same snapshot, experiment, probes and ordered list
of other edits. Repeat every non-frequency edit on every row that needs it.
Changing or omitting a bias edit or switching experiments discards the sweep.
A failed DC solve never supplies a linearization.

`stats.elaboration=frequency` means the frequency changed on an existing
binding, including a repeat at the same frequency. Look for `stats.newton=0`
on subsequent successful points of a nonlinear sweep. `--record` includes
the effective frequency in Hz for every point. See the
[451-point BSIM4 amplifier comparison](../bench/ac/README.md) for timings,
errors and a topology edit.

## Use ordinary Python

From the repository root, run `python3 bench/session/width.py` for a complete
example. The [small client](../bench/session/study.py) uses only the standard
library. It freezes one file at the first request, including any native
includes. Each edit creates a new design in the calling program.

```python
from bench.session.study import study

with study("tests/mi_experiment/filter.mi", experiment="charge") as base:
    slower = base.edit("dut.r", "2kOhm")
    for design in (base, slower, base):
        answer = design.ask(reading="at(step.v(out), 2us)")
        print(answer.value("reading", "V"))
```

Inspect `answer.status(name)` for an optional event. A missing crossing leaves
other measurements available. The client raises an exception if the deck is
invalid or the solve fails. The full response stays available in `answer.row`
when the solve succeeds. A subsequent `ask` can run a new analysis.

## Line protocol

```text
CASE DECK [--experiment NAME] [NAME=VALUE ...] [--ask "MEASUREMENT" ...]
```

* `--batch` is another spelling of `--stream`. Use a single nonempty word for
  the case ID. Mirch returns it in `case`. Double-quote fields containing spaces.
  Inside quotes write `\\` for a backslash and `\"` for a double quote.
* Without `--reuse` each case needs a path. With `--reuse` the simulator
  retains one source snapshot. A path checks files against disk. The special
  path `-` uses the last snapshot, even after the file changes or disappears.
  A new file replaces the snapshot, including when switching between checked
  and native inputs. If the replacement cannot be opened, the older file
  cannot be selected by accident. To pick up a file edit, name its path.
* An `--ask` on the command line applies to every request. Each row can add
  more. Choose distinct result names. Invalid measurements produce a case
  error and the stream stays open.
* Check `solve` and `status` for each case. An invalid request has
  `solve=not_run`. A failed analysis has `solve=failed`. A successful analysis
  with an unavailable measurement has `solve=ok` and `status=incomplete`.
  Each available measurement has a value and unit. Diagnostics go to stderr.
  Close stdin when finished. The aggregate exit status is nonzero if any
  case failed or was incomplete.
* Transient replies can include `stats.sampling` for successful sampled
  measurements. Each name maps to a list of inputs. A pair `[start,end]`
  gives the accepted interpolation interval in seconds for a sample,
  crossing or winning extremum. An integer gives the number of segments
  integrated over the requested window. An elapsed time or cross-region
  difference can have two inputs. An analytical result can have none.
  The [comparison guide](../bench/decision/README.md#how-selective-refinement-works)
  shows why a higher step count elsewhere can be misleading.
* `stats.confirmed_at` gives the sample time in seconds at which the
  [meter](../tests/meter/README.md#when-could-a-controller-act) accepted
  each successful sampled crossing. It can be later than the interpolation
  interval and even the measurement window. For `elapsed` it gives the
  later confirmation when both are known. A missing entry means the
  confirmation time is unavailable. It gives no guarantee about the solver's
  use of future inputs or the time hardware would need.
* `stats.elaboration` reports `fresh` for independent loads, `read` for a new
  snapshot, `rebind` for a new binding, `patch` for direct field updates and
  `probe` for changed requests resolved on an existing layout. The
  [frequency override](#sweep-a-frequency) uses `frequency` for both input
  formats. Other checked edits rebind the parsed program. See the
  [coupled-line experiment](../bench/session/README.md) for cost and accuracy.

## Pass a run to another engineer

```sh
out/mirch --version --json
out/mirch check examples/filter.mi --experiment charge --record
out/mirch run examples/filter.mi --experiment charge dut.c=3nF --record
printf '%s\n' 'base examples/cell/chain.cir' 'edit - C6.c=40f' |
    out/mirch --stream --reuse --record
```

`--record` selects JSON and adds a `mirch.record.v1` object on a successful
binding. `check` writes the same record with `solve: "not_run"`. A failed
solve or missing observation keeps the record. Invalid input may have no
record. The 3 nF example exits 1 and preserves the measurements it did find.

- `record.build` identifies the running executable by SHA-256 and lists
  compiled features. `record.osdi` identifies an explicitly loaded module.
  Hashing requires the OpenSSL 3 runtime. No files are sent anywhere.
- `record.inputs` lists the path, byte count and SHA-256 of every input in
  read order, starting with the root. Includes and imported model cards are
  hashed from the same buffers that were parsed. A frozen row retains its
  original files even if a path now resolves to different bytes. Stdin is
  named `-`. Preserve the original bytes separately.
- `record.request` gives the path as requested, dialect, experiment selector,
  overrides, extra observations, strategy preference, reuse, race and trace
  options. `record.experiment` reports bound settings and measurements in SI
  units except temperature (`temp`, °C). Compare `stats.method` and any
  individual result's `method` for the actual solver. A rerun with `--trace`
  can take a different path and change a close decision. Request `--generic`
  on both runs to compare integrated trajectories.
- A matching record is evidence about inputs. CPU, shared system libraries,
  thread scheduling and floating-point execution can still differ. A path can
  identify a private project. Check before publishing a record. Treat trusted
  model libraries as immutable while in use.

Normal output without `--record` stays unchanged.
