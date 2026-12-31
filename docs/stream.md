# Ask questions from a script

Keep loops, conditionals and design choices in the calling language. Mirch
accepts one case per line and flushes a JSON answer before reading the next
one. You can use the answer to decide what to ask next. To preserve
source bytes and resume interrupted runs, see the [study runner](../tools/study.md).

For SPICE `.step` declarations, [request the axes](step.md#schedule-your-own-cases)
before selecting points, or run the entire grid with `out/mirch step DECK --json`.

[Python API](python.md) · [Line protocol](#line-protocol) · [Run statistics](#run-statistics) ·
[Records](#pass-a-run-to-another-engineer) · [Status and errors](errors.md)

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

For native SPICE decks, `hot - temp=125` sets the operating temperature
to 125 °C for that case, overriding `.temp` or `.options temp`. An explicit
`.param temp` or `.step temp` keeps its original binding. Use
[`tran.temperature`](language.md#reading-a-binding) for a checked `.mi` experiment.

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
For BSIM4, `record.model_bindings` lists the devices bound to each card,
the declaration location and the effective rule. A null rule means an
explicit card reference. Compare these groups across successful requests
to catch two devices exchanging bins even if the counts stay the same.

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

A regular grid can use one binding, one linearization and one JSON reply.
For example, measure the gain and phase of a one-pole filter.

```sh
out/mirch run - <<'CIR'
V1 in 0 ac 1
R1 in out 1k
C1 out 0 1n
.ac dec 10 1k 1Meg
.measure gain v(out) mag
.measure lag v(out) phase
CIR
```

Expect 31 points with the −45° corner near 159 kHz. The checked form is
`tone = ac(band=dec(10, 1kHz, 1MHz))`. To use a scalar AC deck without
editing its source, append `--ac dec 10 1k 1Meg` to the command or stream
row. Pass units for checked input. For example, run
`out/mirch --experiment response tests/mi_experiment/filter.mi --ac dec 10 1kHz 1MHz`.
For a stream put all edits and `--ask` before `--ac`. Choose a grid or a
direct `ac.freq` override for each request. Combining them is an error.

| Scale | Meaning of N | Frequencies starting at a Hz |
|---|---|---|
| `dec` | intervals per decade | a × 10^(k/N) |
| `oct` | intervals per octave | a × 2^(k/N) |
| `lin` | total points | equally spaced including both endpoints |

Start and stop must be positive, ordered and finite in angular frequency.
For `lin`, equal endpoints require exactly one point. Otherwise choose
at least two. Logarithmic grids include k = 0 and end at the last grid
frequency at or below the stop. An aligned final point uses the exact
stop argument, allowing eight binary64 epsilons of relative roundoff.
The spacing stays fixed even if the requested stop is off grid. For
example, `.ac dec 2 1 50` ends near 31.62 Hz. ngspice 47 stretches
that particular grid to 50 Hz. Compare actual frequencies when importing
a sweep. Use an integer N from 1 to 1,000,000 and at most 100,000 points
and one million point–measurement pairs per case.

JSON `sweep` describes `source="frequency"`, `unit="Hz"`, `scale`, `n`,
`start`, `stop` and requested `count`. Each element of `sweep.points` gives
the actual frequency in `value`, the `method`, the number of `newton`
iterations and the usual named `results`. An undefined phase can coexist
with a valid magnitude. Check each status. A failed solve stops the grid.
The reply keeps completed points and adds one-based `sweep.failed_point`,
`sweep.failed_value` in Hz and a top-level `error`. The process exits
nonzero for failures and incomplete measurements. `--record` and
`inspect --experiment-only` retain the requested axis, with `freq`
equal to its start. Port and spectral noise commands default to the
deck grid when no separate frequencies are requested.

[AC reductions](measure.md#measure-a-frequency-response) on a native grid appear once
in top-level `results` after a successful solve. Pointwise probes stay in
`sweep.points[].results`. In Python, use `answer.value(name, unit)` for a
reduction. The record marks each such query with its `reduction`.

The general path reports one `stats.linearizations` per successful grid.
A passive reduction can need zero. Every point has its own numerical
solve. The single `stability` verdict concerns the common bias. A finite
sampled response cannot certify either stability or the absence of a
narrow resonance between samples.

For adaptive refinement or spot frequencies in any order,
keep the scalar AC experiment and select each point in the caller.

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
A failed DC solve never supplies a linearization. A frequency-only retune
also reuses the [equilibrium stability check](../bench/noise/stability.md)
for this binding. Check `stability.status` again after an edit. The gain
can stay identical while a hidden mode starts growing.

`stats.elaboration=frequency` means the frequency changed on an existing
binding, including a repeat at the same frequency. Look for `stats.newton=0`
on subsequent successful points of a nonlinear sweep. `--record` includes
the effective frequency in Hz for every point. See the
[451-point BSIM4 amplifier comparison](../bench/ac/README.md) for timings,
errors and a topology edit.

## Use ordinary Python

[Build a circuit in Python](../examples/python/circuit.md) or open an
existing deck with `study(path)`. Both accept the same design edits.

To screen edits across bias, frequency and transient experiments,
[compare candidates](comparison.md) under named loads. A report keeps
missing events, rejected requests, failed solves and requirement verdicts
separate. It can also consume a resumed study.

The [Python client](../python/mirch/__init__.py) uses the standard library
with Python 3.10+. Install `python -m pip install mirch` in a virtual
environment for the [packaged solver](../README.md#install). The examples
below use files from the repository. Set `MIRCH_ROOT` to its absolute path.

To use a local source build instead, run these commands from the checkout.

```sh
make -s -j4
export MIRCH_ROOT="$PWD"
export PYTHONPATH="$MIRCH_ROOT/python${PYTHONPATH:+:$PYTHONPATH}"
```

Alternatively, install the Python client and its `mirch` command in an
active virtual environment. From the same checkout, replace the
`PYTHONPATH` step with

```sh
python3 -m pip install -e .
mirch --version
mirch run examples/cell/chain.cir
```

An editable install
finds `out/mirch` in the checkout. For `python3 -m pip install .` or to
pin another build, set `export MIRCH_BIN="$MIRCH_ROOT/out/mirch"`.
For short repeated runs, use a stream to pay Python startup only once
or invoke `out/mirch` directly to skip it.

The command, `mirch.find_mirch()` and `study()` try the following in order.

1. An explicit `mirch=path` or the `MIRCH_BIN` environment variable. A bad
   path raises an error so the wrong build cannot silently take its place.
2. The bundled wheel executable, `out/mirch` in a source checkout or
   `bin/mirch` in an extracted release with its `python/` on `PYTHONPATH`.
3. `mirch` on your `PATH`, skipping Python launchers from this package.

Use trusted paths. The client does not search the deck's directory.
The [study runner](../tools/study.md) uses the same search unless you
supply `--mirch`.

```python
from os import environ
from pathlib import Path
from mirch import study

root = Path(environ["MIRCH_ROOT"])
with study(root / "examples/filter.mi", experiment="charge") as base:
    slower = base.edit("dut.c", "3nF")
    for design in (base, slower, base):
        answer = design.ask(reading="at(step.v(out), 2us)")
        print(answer.value("reading", "V"), answer.status("high"))
    tone = slower.experiment("bandwidth").ask()
    print(tone.value("lag", "deg"))
```

The middle run reaches 487 mV at 2 µs and misses the high crossing.
The last transient recovers the original 865 mV. The AC run uses the
larger capacitor. Each `edit` and `experiment` returns a new design,
retaining all previous edits except a field you replace. Extra probes
last one `ask`. Use `probes={"name": "expression"}` on `study` to request
them every time. Native decks accept bodies such as `"v(out) at=2u"`.

- `answer.complete` is false if any measurement was unavailable. Inspect
  `answer.status(name)` for the reason. `value(name, unit)` raises
  `ValueError` for a missing value or wrong unit, and `KeyError` for an
  unknown name. The entire reply is in `answer.row`.
- Catch `mirch.CaseError` inside the block to try another design. Check
  `error.solve` for `not_run` (invalid input) or `failed` (solver failure),
  `error.code` for the diagnostic and `error.row` for details. For a failed
  DC Newton attempt, `error.row["error"]["dc"]` identifies the stage and
  any [failed convergence tests](../tests/diagnose/README.md#which-newton-test-failed).
- The first request names the file. All later requests use the frozen
  snapshot, even after a failed case. Start a new study for a changed file
  or if the first request failed before loading the design.
- Catch `mirch.WorkerError` around the block for a transport error, internal
  error, inconsistent reply, timeout or unexpected exit. The study closes.
  It never silently retries. `timeout=120` sets the default seconds per
  request and for shutdown. Replies are limited to 16 MiB. Use a separate
  study per thread or process.

Pass `generic=True` to request the general solver, `osdi=path` for a
trusted module or `record=True` for [run records](#pass-a-run-to-another-engineer).
For several trusted modules pass `osdi=[first, second]`. With records,
the client checks every path and hash in load order.
With records, the client checks each bound request and the measurement
names and units. It rejects a changed build, module or new input hash
after the first recorded binding. The records live only in your replies.
For durable plans and restart, use the [study runner](../tools/study.md).

For a [native DC sweep](native.md#dc-source-sweeps), read each drive
and its scalar answer in order. Pass `"V"` or `"A"` to check the
swept source unit. Here the final input is the same on both paths.

```python
with study(root / "tests/dc/latch.cir", mirch=root / "out/mirch") as base:
    for design in (base, base.edit("lo", 1.8).edit("step", -.01)):
        points = list(design.ask().sweep("V"))
        drive, result = points[-1]
        print(drive, result.value("q", "V"), result.row["seed"])
```

If a point fails, `ask()` raises `CaseError`. Its `row["sweep"]` gives
the solved prefix, failed drive and one-based point number. A new
`ask()` always starts a new sweep.

With the [three-corner ASAP7 project](pdk.md#run-one-design-at-several-corners),
select the module that goes with the cards and switch corners in memory.
Use the verified manifest to move every named model import together.

```python
from mirch import ProcessCorners

project = root / "out/fins"
with study(project / "inverter.mi", mirch=root / "out/mirch",
           osdi=project / "process.osdi", record=True) as cell:
    corners = ProcessCorners.bind(project, cell.ask())
    for corner in corners.sections:
        result = corners.ask(cell, corner)
        print(corner, result.value("fall_delay", "s"))
```

Changing just one of two imports can [reverse a receiver verdict](../examples/python/corners.md).
Try the [two-probe experiment](../examples/python/README.md) to see how
a script can distinguish two circuits with identical voltage traces.

To choose the next drive from a measurement in the same transient,
try [sampled feedback](feedback.md). The Python controller replays the
physical history and checks predicted commands against actual readings.

### Sample a bit pattern

An [eye measurement](../python/mirch/eye.py) asks for all selected phases
in one transient. Times are absolute seconds for bit zero. Each later bit
is one unit interval (`ui`) after the preceding bit. For a 4 Gb/s receiver
with a known 16-bit pattern, replace 48 separate measurements with

```python
from mirch import study
from mirch.eye import Eye

eye = Eye("v(rx)", "0000101011110010", ui=250e-12,
          first=(1.265e-9, 1.325e-9, 1.385e-9))
with study("link.cir", mirch="out/mirch") as link:
    answer = link.ask(**eye.probes)
    for phase in eye.read(answer):
        print(phase.first, phase.height, phase.lowest_one, phase.highest_zero)
```

For a checked experiment use the qualified signal, e.g. `step.v(rx)`.
The height is the smallest sampled one minus the largest sampled zero
in volts. A negative height shows overlap. The limiting indices start
at zero. Read `phase.samples` to see the pattern history. A missing
sample stops the calculation. Pick the phase that matches the receiver
clock before comparing designs. This finite pattern can miss a worse
sequence or a glitch between strobes.

### Ask independent questions in groups

When you know several edits in advance, `ask_many` can overlap the
simulator’s work with sending the next requests. Supply any iterable of
designs from **one study**. Results arrive in input order. For example,
the middle edit below has the wrong dimension. The last one still runs.

```python
from mirch import ask_many, CaseError

with study(root / "examples/filter.mi", mirch=root / "out/mirch",
           experiment="charge") as base:
    sizes = ["1nF", "3s", "3nF"]
    designs = (base.edit("dut.c", size) for size in sizes)
    results = ask_many(designs, jobs=2, probes={"reading": "at(step.v(out), 2us)"})
    for size, result in zip(sizes, results, strict=True):
        if isinstance(result, CaseError):
            print(size, result.code)
        else:
            print(size, result.value("reading", "V"), result.status("high"))
```

Each rejected or failed case yields a `CaseError` **as a value**. Missing
measurements still belong to an `Answer`. A `WorkerError` closes the study
and raises before any result from the affected chunk is released.

The iterator reads and checks a whole chunk before yielding its first
result. It defaults to `chunk_size=32` and accepts 1 through 128. Breaking
early can leave some completed work unused. No replies remain in flight.
For adaptive loops, use `design.ask()` to decide each edit after seeing
the previous result. Reduce the chunk size for large records. Each chunk
allows 16 MiB of replies, and multi-case chunks allow 16 MiB of requests.
The timeout runs until the next complete reply and restarts on each row.

### Use several CPU cores

Use `out/mirch --threads 1 --stream --reuse` for each process in an
external sweep, or export `MIRCH_THREADS=1` before starting the sweep.
The command-line option takes precedence. Both accept a positive decimal
integer and apply to the entire process, including the calling thread.
These controls cover transient BSIM4 and OSDI evaluation. The default
build supports up to eight lanes per team, further limited by the number
of allowed CPUs on Linux. Other computations and external libraries can
have their own scheduling policies.

With neither setting, plans below 1,024 compact devices begin serially
and can [start workers](../models/bsim4/README.md#worker-dispatch) for
expensive evaluations. Try `--threads 4` to request workers immediately
from 16 devices. Smaller plans, shared mutable handles and thread startup
failures can keep execution serial. Compare [one and sixteen concurrent
processes](../models/mixed/README.md#one-process-or-sixteen) before
choosing a setting for a large sweep.

For expensive independent solves, use `ask_many(designs, jobs=8)` or
[`screen.live(base, jobs=8)`](comparison.md). Both default to `jobs=1`
and accept 1 through 128. The study starts at most one process per design
in a chunk, up to `jobs`. It assigns work round-robin within each chunk,
checks every reply and returns results in the original order. An ordinary
`base.ask()` still uses the first process. Keep calling from the thread
that opened the study.

When a chunk uses several processes, the client defaults each child to
`MIRCH_THREADS=1`. Set the variable before opening the study to choose
a different per-process limit. A solo study starts with the normal
simulator defaults. On first expansion under the default policy the
client takes the solo process's snapshot and reopens it with the new
limit. It verifies the same frozen inputs for every replacement before
returning any answers. Further chunks keep the existing workers and
their limits even when fewer designs remain.

Choose `jobs` for available memory and cores. A short AC sweep can be
faster with one warm process. Changing which cases share a cache can
change work counters and floating-point roundoff. The shared 16 MiB limit
still applies across the chunk. Timeouts apply independently per process.
An interrupted exchange or a failed worker closes the entire pool.

When growing the pool, each new worker opens the first request's file,
experiment and edits without repeating the solve. The client compares the
original snapshot's ordered paths, byte counts and hashes, the executable
and any explicit module before releasing the chunk. This check needs an
up-to-date simulator and the OpenSSL 3 runtime even with `record=False`.
Growing after a file changed or disappeared can raise `WorkerError`.
Already open workers keep using their frozen copies. If a launcher supplies
an implicit external module, use `record=True` before a serial first ask
so new workers can verify the same module.

### Sweep a circuit in one request

Start with a scalar AC experiment. A logarithmic grid takes intervals
per decade (`dec`) or octave (`oct`). The stop is an upper bound.
For a linear grid (`lin`), give the total number of points.

```python
with study(root / "examples/filter.mi", experiment="bandwidth") as base:
    response = base.ac("dec", 2, "1kHz", "2MHz").ask()
    for hz, point in response.sweep("Hz"):
        print(hz, point.value("amplitude", "V"), point.value("lag", "deg"))
```

The last of these seven samples is 1 MHz. Use `base.ask().sweep("Hz")`
if the deck already defines a sweep. A single stream row can append
`--ac dec 2 1kHz 2MHz` after all edits and probes.

To sweep an operating point, supply one or two independent sources.
The [mirror](../tests/mi_device/mirror.mi) example tests how much the
copy current changes when its drain voltage differs from the reference.

```python
with study(root / "tests/mi_device/mirror.mi", experiment="match") as base:
    grid = base.dc("offset", "-20mV", "20mV", "20mV",
                   outer=("bias", "10uA", "20uA", "10uA")).ask()
    for (offset, bias), point in grid.sweep("V", "A"):
        print(offset, bias, point.value("source_current", "A"))
```

The first source varies fastest. Supply units in source order, including
both for a nested `.dc` deck. Native decks take SI values or native suffixes.
A stream row can append `--dc offset -20mV 20mV 20mV bias 10uA 20uA 10uA`.
After either kind of sweep a plain `base.ask()` still uses the deck's
analysis. Failed sweeps raise `CaseError` with any completed prefix and
the failing coordinate in `error.row["sweep"]`.

### Repeat a statistical sample

Use `study(path, seed=42)` to supply an unsigned 64-bit seed for
statistical expressions. Vary it across designs with
`ask_many((base.seed(i) for i in range(12)), jobs=3)`.
Each request carries its own `--seed N` and a recorded run includes
`record.request.seed`. Calling `base.seed(None)` restores unseeded
evaluation, which rejects active statistical functions.

For a library that [expands distribution parameters](native.md#choosing-the-sampling-scope),
open `study(path, seed=42, sampling="ngspice47", record=True)`.
Compare with `base.sampling("native").ask()` on the same frozen files.
A stream accepts `--sampling native` or `--sampling ngspice47` alongside
`--seed` before the analysis selector. Changing either rebinds the
captured inputs, including model cards, and invalidates the prior
linearization. Keep the policy and seed together for replay.

### Measure loop stability

On an AC experiment with a static series 0 V source named `Vloop`,
request `loop = base.stb("Vloop", band=(10, "1Meg", 101)).ask()` for
a native deck. The logarithmic band includes both endpoints. Read
`loop.loop_gain()` for (Hz, complex return ratio) pairs. Check
`loop.row["unity_status"]` before using `phase_margin_deg`. A missing
or ambiguous crossing can leave the margin unset on a successful run.
Inspect `unity_crossings`, `phase_crossings` and `stability` separately.

For a pair of probes use `diff_probe=("Vp", "Vn")` instead and add
`common_mode=True` to excite their common mode. Supply `wrt=["Cc.c", "Rz.r"]`
for phase margin slopes in degrees per SI unit. The corresponding stream
selector is `--stb --probe Vloop --band 10 1Meg 101 --wrt Cc.c --wrt Rz.r`.

Try the [regulator](../bench/stb/regulator.cir) with a stronger error
amplifier. Check both the margin and the equilibrium diagnosis.

```python
with study(root / "bench/stb/regulator.cir", record=True) as base:
    feedback = base.stb("Vloop", band=(1, "1Meg", 91), wrt=["Cc.c", "Rz.r"])
    for design in (feedback, feedback.edit("gm", "3m")):
        loop = design.ask().row
        print(loop["unity_status"], loop["phase_margin_deg"], loop["stability"]["status"])
```

### Follow a mixer through one period

The [mixer](../examples/pss/mixer.cir) multiplies an input by a 1 MHz
sine. A 100 kHz probe produces sidebands at positive and negative
frequencies. The output filter attenuates each differently. Keep the
signed frequency when interpreting the complex gain.

```python
with study(root / "examples/pss/mixer.cir", record=True) as base:
    gain = base.pss("1u", probe="out", pac=("Vsig", "100k", 2)).ask()
    for band in gain.row["pac"]["sidebands"]:
        print(band["output_hz"], complex(band["re"], band["im"]))
    noise = base.pss("1u", probe="out", pnoise=("Rn", "100k", 2)).ask()
    print(noise.row["pnoise"]["contribution_v2_per_hz"])
```

The corresponding stream selector is
`--pss --period 1u --probe out --pac Vsig 100k 2`. Add `--wave` or
`wave=True` for one cycle of time and voltage samples. For the
[free oscillator](../examples/pss/tank.cir), replace the period with
`rise=("tank", 0), warmup="16n"` and use `probe="tank"`.
For driven noise, select one device or use `pnoise=("@all", "100k", 2)`
for all supported noise sources. For [oscillator phase](shooting.md#oscillator-phase-noise)
use `base.pss(rise=("x", 0), warmup="7u", phase_noise=("@all", "1k", 2))`
on [the tunable oscillator](../examples/pss/phase.cir). Read
`answer.row["phase_noise"]["ssb_dbc_per_hz"]` after `.ask()`.
Check convergence with sideband count and timestep independently.
See [shooting limits](shooting.md).

### Read a Jacobian from Python

Each row below is an output and each column is an input. The order is
the insertion order of the names you supply. Use canonical SI units for
checked bindings and the reported measurement units for outputs.

```python
from mirch import Differentiable

with Differentiable("examples/filter.mi", {"dut.r": "Ohm", "dut.c": "F"},
                    {"lag": "deg", "amplitude": "V"}, experiment="bandwidth") as sim:
    (phase, gain), (dphase, dgain) = sim([1000, 1e-9])
    print(phase, dphase[1] * 1e-12)  # −45 degrees and about −0.02865 degrees per pF
    print(sim.derivative_scope)
```

Pass a `Circuit` or a path. For native SPICE pass a list of parameter
names such as `["R1.r", "C1.c"]` and supply numbers in SI. Checked
parameters take an ordered mapping as above, with `"1"` for a scalar.
Use `sim.value_and_grad(x)` with exactly one selected output to get its
value and a flat gradient. This works as a SciPy `jac=True` callback.
For a full example with SciPy, PyTorch and JAX, see
[fit a loaded RC filter](../examples/python/differentiable.md).
A rejected edit, failed solve, or unavailable selected measurement raises.
After a missing crossing, try another point in the same session.

The default stream keeps the executable in a separate process. For a trusted
deck, [build the shared library](../lib/README.md) and pass
`backend="native"` in place of `mirch=...` to run inside Python.
Use `library=path` if it lives elsewhere. Pass a writable contiguous
binary64 vector to borrow its input buffer during the call. For raw
row-major output buffers, use `mirch.NativeSession` directly.

The stream sends one sensitivity request per column with the entire
input vector. It rejects inconsistent output values across columns.
Use a single DC point, AC tone or transient experiment. Inspect
`sim.derivative_scope` after each call. Compact geometry can involve
numerical derivatives, and [shared native parameters](../tests/gradients/shared.md)
can use centered rebindings. A transient slope describes a particular
event and accepted time grid. Validate finite changes with a new solve
and check which event you measured.

### Differentiate a design edit

Each row can append `--sensitivity` after edits and probes. It accepts the
same `--wrt NAME`, `--compact-geometry`, `--no-compact-geometry` and
`--delvto` options as the sensitivity command. An ordinary request on the
same stream still measures the original circuit.

```python
with study(root / "examples/filter.mi", experiment="bandwidth", record=True) as base:
    point = base.sensitivity("dut.c").ask()
    print(point.value("lag", "deg"), point.derivative("lag", "dut.c", "deg"))
    print(base.edit("dut.c", "1.01nF").ask().value("lag", "deg"))
```

For a grid, use `sensitivity --json` directly on a deck with an AC band.
On a scalar deck append `--ac dec 20 1k 1Meg` to the command or after
the stream row's `--sensitivity` options. Use checked units for a .mi file.

```python
with study(root / "examples/filter.mi", experiment="bandwidth", record=True) as base:
    grid = base.ac("dec", 20, "1kHz", "1MHz").sensitivity("dut.c").ask()
    for hz, sample in grid.sweep("Hz"):
        print(hz, sample.derivative("lag", "dut.c", "deg"))
```

The coupled adjoint shares the DC bias, its derivatives and the DC adjoint
factorization across the grid. Each point gets a new complex solve and
adjoint. Shared `parameters` and `derivative_scope` describe all points.
Read `sweep.points[i].results` like the scalar response, including
`frequency_derivative` for the slope per Hz when available. The grid
holds its frequencies fixed. Use scalar AC for edits that move frequency.
Limit adjoint requests to one million point–measurement–direction triples.
A later failed solve preserves completed points and reports the first
failed frequency. See the [TL072 feedback check](../bench/macromodel/README.md#feedback-derivatives).

At the original pole the phase is −45°. The slope is −0.5 rad per nF,
about −2.865 × 10¹⁰ degrees per farad. The linear prediction for a 1%
increase is −45.2865°. Recheck finite edits with a fresh solve.

Omit `wrt` to ask about all supported physical fields. Read the parameter
names and nominal values in `answer.row["parameters"]` and inspect
`derivative_scope` for what stayed fixed. `derivative(name, field, output_unit)`
requires an available measurement and reports its slope per SI unit of
the parameter. Pass `compact_geometry=True` for strict geometry derivatives,
`False` to hold geometry fixed or `delvto=True` to include threshold shifts.

### Ask for bias, noise or S-parameters

A [low-pass filter](../examples/filter.mi) at its pole has an output
admittance of `(1+j)/1000` S with the ideal source shorted. Looking into
the output against 1 kΩ, expect S11 = −0.2 − 0.4j.

```python
from mirch import CaseError, ask_many, study

with study(root / "examples/filter.mi", mirch=root / "out/mirch",
           experiment="bandwidth", record=True) as ac:
    passive = ac.edit("drive.ac", "0V")
    requests = [ac.bias("dut.feed"), ac.noise("drive", observe="amplitude"),
                passive.ports("out,0,1kOhm"), ac]
    replies = list(ask_many(requests))
    for reply in replies:
        if isinstance(reply, CaseError):
            raise reply
    bias, noise, waves, gain = replies
    print(bias.row["devices"]["dut.feed"]["terminals"]["p"]["i"])
    print(noise.status("amplitude"), noise.row["results"]["amplitude"]["points"])
    print(waves.s(1, 1), gain.value("amplitude", "V"))
```

Each selector returns a new design. Keep using `ac` for the deck's
measurements. Call `ac.bias().ask()` for a single request. As with
ordinary solves, inspect `answer.complete` and keep the full `answer.row`
for units, assumptions and diagnostics.

- [Bias](bias.md) returns `nodes` and `devices`. Supplying one device
  omits the node table and the other devices.
- [Ports](../bench/ports/README.md) require zero AC drive. Supply port
  strings in order and optionally `freq=["1MHz", "2MHz"]`,
  `linear=("1MHz", "2MHz", 11)` or a log-spaced `band=(low, high, count)`.
  `answer.s(2, 1)` returns S21 as ordered (Hz, complex) pairs. Only
  ports supports `generic=True` among these three reports.
- [Noise](../bench/noise/README.md) accepts `band`, `observe` (one
  name or a list of magnitude observations), `contributors=True`,
  `sampled=True`, `kelvin`, `mute` (resistor names), `inject` (pairs
  of current source and amplitude per √Hz) and `cross` (pairs of
  observations). `answer.status(name)` reads the trace's `input_status`.
  A zero gain can leave a valid output spectrum and no input spectrum.
  For thermal sample differences, use
  `base.noise(differences=[("left", "right", "150n")])` on a native RC
  deck, optionally with `aperture`. Read `answer.row["differences"]`.
- Use ordinary `ask()` on a harmonic balance deck. Use `value` for its
  scalar harmonic measurements and `bias()` for quiescent values.

The stream takes the same options after each row's edits. Put extra
`--ask` measurements before `--noise`. Bias and ports reject extra probes.
The selectors use the bound circuit and produce the command's JSON
fields with a case ID, solve state and status. File export and additional
network files are outside this interface. With `--record`,
`record.request.analysis` preserves the exact selector and arguments.
`record.experiment` describes the original bound experiment.

```sh
out/mirch --stream --reuse --record --experiment bandwidth <<'CASES'
dc examples/filter.mi --bias dut.feed
psd - --noise --input drive --observe amplitude
load - drive.ac=0V --ports --port out,0,1kOhm
ac -
CASES
```

## Inspect before solving

Check what a script actually changed. The second case below selects a
different experiment and returns to the original component values.

```sh
out/mirch --stream --inspect --reuse <<'CASES'
loaded examples/filter.mi --experiment charge dut.c=3nF
nominal - --experiment bandwidth
CASES
```

To inspect one item, put its name after the deck path. The same selection
works on the command line and in a stream. A named inspection uses text
by default on the command line. Ask for `--json` before or after the item.

```sh
out/mirch inspect examples/filter.mi dut.store --experiment charge dut.c=3nF --json
out/mirch --stream --inspect --reuse --experiment charge <<'CASES'
loaded examples/filter.mi dut.store dut.c=3nF
wiring - dut.output
timing - rise
nominal - dut.store
CASES
```

Named JSON replies preserve the full circuit's analysis settings and node
count. `item` echoes the request. Look for the device in `devices`, the
measurement in `queries` or `derived`, and checked values and their inputs
in `bindings`. Derived measurements include their primitive queries.
A terminal alias resolves to the physical `node` and its connected devices.
In native input a device or measurement takes precedence over a node of
the same name. Unknown items return `E_NAME`. Each row starts afresh.

Each successful stream reply contains the selected `--inspect` object plus `case`,
`status=ok` and `solve=not_run`. Standalone `inspect DECK --json` includes
the same fields with `case=default`, even without an item name.
Inspecting a circuit checks bindings and
prepares models. Even two contradictory voltage sources can pass this
step. Request a simulation to find out whether the circuit solves.
Use `--record-inputs` to include the fingerprints of the files read.

For a large circuit add `--experiment-only` to `--inspect`. This keeps
the analysis settings, observations and imports, skipping the netlist,
bindings and model cards. The `dc_voltages` object maps each constant
independent voltage source to its signed voltage in volts after overrides.
A time-dependent source is absent even if all its samples have the same
value. This is how [compare](../bench/decision/README.md) checks its
energy conversion without transferring every device for every edit.

## Line protocol

```text
CASE DECK [--experiment NAME] [NAME=VALUE ...] [--ask "MEASUREMENT" ...]
```

* `--batch` is another spelling of `--stream`. Use a single nonempty word for
  the case ID. Mirch returns it in `case`. An invalid UTF-8 ID rejects that
  row with `E_CASE`, `case=null` and the original bytes in `case_hex`.
  Other JSON strings show a replacement character for each malformed byte.
  Double-quote fields containing spaces.
  Inside quotes write `\\` for a backslash and `\"` for a double quote.
* Without `--reuse` each case needs a path. With `--reuse` the simulator
  retains one source snapshot. A path checks files against disk. The special
  path `-` uses the last snapshot, even after the file changes or disappears.
  A new file replaces the snapshot, including when switching between checked
  and native inputs. If the replacement cannot be opened, the older file
  cannot be selected by accident. To pick up a file edit, name its path.
* In a simulation stream with `--reuse`, `CASE - --snapshot` identifies the
  original frozen inputs, build and explicitly loaded module. Supply
  `--record` or `--record-module` at startup to fingerprint an external
  module. To initialize another worker, use `CASE DECK --snapshot` with
  the first case's edits and experiment. This binds without solving.
  The `mirch.snapshot.v1` record reports ordered input paths, byte counts
  and SHA-256 digests even if a later section omits a file. An empty list
  means no loaded snapshot. Check `binding_error` separately. A rejected
  edit can still leave usable inputs. A successful snapshot query
  (`solve=not_run`, `status=ok`) makes no claim about the circuit.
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
* `--profile` implies `--generic` and adds [transient timings and trial counts](../tests/transient/README.md#profile-a-transient)
  to `stats.profile` for each solved transient without transmission lines.
* `--newton-log` implies `--profile` and sends [rejected trials and recovery](../tests/transient/README.md#follow-a-rejected-step)
  to stderr, including the last Newton balance when a solve fails.
  A new row starts all counters at zero, including with `--reuse`.
* `stats.jump_quadratures` maps an integral or its derived energy to the
  number of [post-corner intervals](../tests/corner/README.md#clipped-windows)
  where the SDIRK stage mean replaced an unresolved trapezoid. Zero counts
  are omitted. These internal stages are absent from the accepted-point CSV.
* `stats.confirmed_at` gives the sample time in seconds at which the
  [meter](../tests/meter/README.md#when-could-a-controller-act) accepted
  each successful sampled crossing. It can be later than the interpolation
  interval and even the measurement window. For `elapsed` it gives the
  later confirmation when both are known. A missing entry means the
  confirmation time is unavailable. It gives no guarantee about the solver's
  use of future inputs or the time hardware would need.
* `stats.elaboration` reports `fresh` for independent loads, `read` for a new
  snapshot, `rebind` for a new binding, `patch` for direct field updates and
  `probe` for changed requests resolved on an existing layout. Native
  `tran.maxstep`, `tran.maxsteps`, `tran.rtol` and `tran.atol` overrides can use the same patch
  path as device edits. Each row starts with the deck's controls. The
  [frequency override](#sweep-a-frequency) uses `frequency` for both input
  formats. Other checked edits rebind the parsed program. See the
  [coupled-line experiment](../bench/session/README.md) for cost and accuracy.

## Run statistics

For a single ordinary solve, read these fields under `stats`. The
[reporter](../src/main.cpp) omits many optional fields when inactive.
Sweeps and specialist commands have their own summaries. A counter
measures work in that method. Compare accuracy separately.

| Fields | Interpretation |
|---|---|
| `method`, `dispatch`, `elaboration` | Selected solver, optional dispatch explanation and [binding path](#line-protocol) |
| `original_unknowns`, `unknowns` | System size before and after top-level reduction |
| `steps`, `rejected`, `newton` | Step, rejection and Newton iteration counts |
| `solves`, `factors`, `factor_columns` | Linear solves, factorizations and columns factored |
| `worst_backward_error`, `underflow_rows` | Largest reported linear backward error and rows affected by underflow |
| `seconds`, `simulated_per_second` | Elapsed seconds from loading through measurement, and stop time divided by that duration when finite and positive. Excludes process launch and output. |
| `profile`, `sampling`, `confirmed_at`, `jump_quadratures` | Optional timing breakdown and [per-result sampling evidence](#line-protocol) |
| `extremum_at` | Map from measurement name to winning time in seconds for reported transient extrema |
| `control`, `order_limit`, `peak_order`, `order_drops`, `scaled_residual` | Projected BDF control, order cap, highest order, order reductions and scaled residual |
| `trap_restarts` | Trapezoidal restarts |
| `dc_shunt_attempts`, `dc_supply_steps`, `dc_relaxations` | Attempted bias continuation stages |
| `dc_floating`, `dc_stack_update_V`, `stack_gauge`, `stack_start` | Free stack nodes, exceptional stack correction in volts, gauge choice or assumed initial charge solution |
| `nodeset`, `ic`, `prebias` | [Startup conditions](transient.md) and available clamp information |
| `ac_references` | Local voltage reference nodes for floating AC components |
| `regions`, `largest_region` | Counts by regional method and largest region size |
| `hb_samples`, `hb_order_probe` | Harmonic balance sampling work and order comparison or reason unavailable |
| `active_states`, `device_evals` | States retained and device evaluations on specialized paths |
| `logic_pruned`, `logic_reused`, `logic_computed` | Local logic work skipped, reused or computed |
| `feed_step`, `feed_ramps`, `feed_reused`, `feed_computed` | Feed path step in seconds, ramp count and reuse counters |

## Pass a run to another engineer

```sh
out/mirch --version --json
out/mirch check examples/filter.mi --experiment charge --record
out/mirch run examples/filter.mi --experiment charge dut.c=3nF --record
printf '%s\n' 'base examples/cell/chain.cir' 'edit - C6.c=40f' |
    out/mirch --stream --reuse --record
```

For [statistical parameters](native.md#statistical-parameters), supply
`--seed N` once on the command line for a common sample, or once on each
row for different samples. Place it before any row analysis flag.
A seed on a row applies only to that row, even with frozen sources.

```sh
printf '%s\n' 'first pair.cir --seed 17' 'next - --seed 18' 'repeat - --seed 17' |
    out/mirch --stream --reuse --record
```

`--record` selects JSON and adds a `mirch.record.v1` object on a successful
binding. `check` writes the same record with `solve: "not_run"`. A failed
solve or missing observation keeps the record. Invalid input may have no
record. The 3 nF example exits 1 and preserves the measurements it did find.

- `record.build` identifies the running executable by SHA-256 and lists
  compiled features. `record.osdi` identifies an explicitly loaded module.
  On Linux hashing requires the OpenSSL 3 runtime. No files are sent anywhere.
- `record.inputs` lists the path, byte count and SHA-256 of every input in
  read order, starting with the root. Includes and imported model cards are
  hashed from the same buffers that were parsed. A frozen row retains its
  original files even if a path now resolves to different bytes. Stdin is
  named `-`. Preserve the original bytes separately.
- `record.request` gives the path as requested, dialect, experiment selector,
  overrides, extra observations, strategy preference, reuse, race and trace
  options. A seeded binding also records `request.seed` as an unsigned
  integer and `request.sampling` as `native` or `ngspice47`. An explicit
  policy is recorded even without a seed. Preserve all 64 bits when reading JSON.
  `record.experiment` reports bound settings and measurements in SI
  units except temperature (`temp`, °C). Compare `stats.method` and any
  individual result's `method` for the actual solver. A rerun with `--trace`
  can take a different path and change a close decision. Request `--generic`
  on both runs to compare integrated trajectories.
- A matching record is evidence about inputs. CPU, shared system libraries,
  thread scheduling and floating-point execution can still differ. A path can
  identify a private project. Check before publishing a record. Treat trusted
  model libraries as immutable while in use.

For a cheaper check across many processes, `--record-inputs` returns
`record.schema = mirch.inputs.v1` and the same `record.inputs` array.
It skips the executable and module fingerprints, request and experiment
metadata. Use it on runs, checks, simulation streams and full JSON
inspections. Select one recording mode. On Linux both need the OpenSSL 3 runtime.
Ordinary runs omit the record.

```sh
out/mirch --inspect examples/filter.mi --experiment charge --record-inputs
out/mirch run examples/filter.mi --experiment charge --record-inputs
```

The first command returns the unwrapped circuit with a record. Add
`--json` explicitly to include `case`, `solve` and `status` on full
inspection. Item and stream JSON inspections include these fields.
On a run, combine `--json --explain` to keep the reply on stdout and
send the method explanation as plain text to stderr.

The [comparison tool](../bench/decision/README.md#when-a-file-changes-during-comparison)
uses these fingerprints to catch edits between inspection and simulation.
