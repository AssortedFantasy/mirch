# Which edits meet the requirements?

Give [Comparison](../python/mirch/comparison.py) a fixed set of design
edits, operating conditions, experiments and requirements. It returns a
verdict for each edit and the evidence at each condition. Python still
chooses which edits to try, how to generate loads and which passing option
to use. For numerical refinement of close transient margins, see
[compare](../bench/decision/README.md).

## A missing edge can mean two things

The [RC example](../tests/comparison/filter.mi) must reach 90% once by
5 µs. A missing second crossing is desirable. A missing first crossing
leaves the required time unavailable. Run from the checkout after `make`.

```sh
PYTHONPATH=python python3 - <<'PY'
from hashlib import sha256
from pathlib import Path
from mirch import study
from mirch.comparison import Absent, Comparison, Limit

deck = Path("tests/comparison/filter.mi")
screen = Comparison(
    candidates={"small": {"c": "1nF"}, "large": {"c": "3nF"}},
    conditions={"fast": {"r": "500Ohm"}, "slow": {"r": "1kOhm"}},
    requests={"idle": ("bias", {}), "ac": ("response", {}), "edge": ("step", {})},
    checks={
        "bias": Limit(("idle", "voltage"), "V", at_least=.99, at_most=1.01),
        "gain": Limit(("ac", "gain"), "V", at_least=.4),
        "deadline": Limit(("edge", "high"), "s", at_most=5e-6),
        "no_repeat": Absent("edge", "extra"),
    },
    revision=sha256(deck.read_bytes()).hexdigest(),
    jobs=2,
)
with study(deck, record=True) as base:
    report = screen.live(base)
for name, result in report["candidates"].items():
    print(name, result["verdict"], result["coverage"], result["checks"])
print(report["candidates"]["large"]["points"]["slow"]["checks"])
PY
```

For longer sweeps, choose [parallel workers](stream.md#use-several-cpu-cores)
with `jobs` and bound the number of pending designs with `chunk_size`.
Set `jobs` on the comparison or override it for one call with
`screen.live(base, jobs=4)`. The [compensation script](../examples/compensation/screen.py)
also accepts `--jobs 4`. The defaults are one process and 32 designs per chunk. Host checks run in
plan order on the calling thread. A worker failure raises `WorkerError`
before `live` can return a report.

Both candidates have four `ok` and two `incomplete` replies. The small
capacitor passes all eight checks. The large one passes seven. At 1 kΩ
its predicted first crossing takes ln(10) × 3 µs ≈ 6.91 µs. The measured
time in the 5 µs window is unknown. If absence itself violates the spec,
add a check on the final voltage or a separate event requirement matching
the receiver. Avoid treating a missing time as zero.

- Names identify `candidate/condition/request` and exclude whitespace
  and `/`. Give each request a checked experiment name (empty for a native
  deck) and its own edits. Use different fields for the three sets of edits.
  The literals have the deck's syntax. Use an unedited `record=True`
  [study](stream.md#use-ordinary-python) without shared probes.
- `Limit` checks available values in the declared result unit. For a
  derived quantity, pass a Python function instead of the pair. Its
  argument `get(request, probe, unit)` checks each input. An unavailable
  input propagates to that check. A wrong unit, programming error or
  nonfinite result raises. Python owns the formula and its output unit.
- `Absent` only accepts a direct rise or fall measurement. It passes on
  `no_crossing_in_window`, fails on an observed event and stays unknown on
  uncertainty. Unused missing measurements remain in `points[name].issues`.
- A pending request, failed solve or invalid edit blocks a pass. A
  confirmed violation still rules out a candidate even with other unknowns.
  Each candidate separates request `coverage` from requirement `checks`
  and retains transport failure counts. The [test](../tests/comparison/check.py)
  adds conflicting ideal sources and a bad unit, then exercises recovery.
- `screen.verdict(report, name)` checks a saved result against the current
  candidate patch, requested conditions, experiment grid, limits and
  `revision`. A tested subset is allowed. Other changes return
  `outside_evaluated_set`. Supply a nonempty JSON revision for reuse.
  Include every relevant source, model, generator and host calculation
  in that identity. Include the build if it matters to the review.
  The library records the original solver and inputs and checks their
  consistency across bound rows. Only the caller knows which files and
  assumptions should be current. Keep the report and database private.

## When a section skips a file

Start a live comparison with a case that reads all the needed inputs.
A different model section may read fewer nested includes. Every file it
reads must still have its original path and hash. Repeating the same set
of sections must reproduce the same ordered file visits. When multiple
selections occur, `identity.bindings` records the inputs for each.

In the [section test](../tests/comparison/check.py), a 1 V diode-connected
MOS draws 100 µA/V² × (1 V − Vth)². The default section includes a 0.4 V
threshold card. The alternate defines a 0.2 V card inline. The sequence
draws 36, 64 and 36 µA as the source count changes from three to two and
back to three. A third section needs an unrecorded path. Even with
identical bytes there, the comparison leaves the answer unknown.
The [study runner](../tools/study.md#replay-a-process-sweep) captures the
unedited default first, so a saved plan may start with the shorter section.

## Compensation across three loads

The [amplifier](../examples/compensation/amplifier.mi) adapts the
[AC sweep](../bench/ac/README.md) to share one checked design across
DC, AC and transient experiments. Use a [BSIM4 build](models.md#build-the-example-once).
With an existing combined kit use `engine=out/models/bin/solver`.
For just BSIM4 with the pinned sources already available, try the following.

```sh
python3 tools/models.py bsim4
engine=out/models/bsim4/bin/solver
amp=examples/compensation/screen.py
python3 "$amp" --mirch "$engine" --output out/amp.json
python3 "$amp" --review out/amp.json --loads 2.5
python3 "$amp" --review out/amp.json
python3 "$amp" --review out/amp.json --loads 15 --miller 1.8 2.4
python3 "$amp" --mirch "$engine" --loads 15 --miller 1.8 2.4 --output out/extra-load.json
```

The [screen](../examples/compensation/screen.py) requires DC output
0.800 ± 0.001 V, sampled peaking ≤ 0.5 dB relative to 1 Hz, at least
5 MHz of sampled half-power bandwidth and settling in 200 ns. The AC
input is 1 V. There are 50 intervals per decade from 1 Hz to 1 GHz and
an explicit 5 MHz sample. Bandwidth reports the last sample before the
first drop below 1/√2 of the initial magnitude, capped at 1 GHz.
Settling measures time from the end of the 10–11 ns, 40 mV input ramp
until the output stays within 0.880 V ± 0.8 mV through 500 ns.
The refined transient uses 250 ps maximum steps, `rtol=2e-6` and `atol=2nV`.
The coarser run is diagnostic.

| Miller capacitor | Settling at 2.5 pF | At 5 pF | At 10 pF | Worst sampled peak | All three |
|---|---:|---:|---:|---:|---|
| 0.6 pF | 20.21 ns | 35.26 ns | 66.12 ns | 5.503 dB | Fail |
| 0.9 pF | 11.83 ns | 29.38 ns | 43.55 ns | 2.618 dB | Fail |
| 1.2 pF | 23.99 ns | 14.14 ns | 47.69 ns | 1.071 dB | Fail |
| 1.8 pF | 42.48 ns | 36.57 ns | 33.91 ns | 0.000 dB | Pass |
| 2.4 pF | 60.04 ns | 55.24 ns | 41.21 ns | 0.000 dB | Pass |

For fastest settling among passing options, 0.9 pF wins at 2.5 pF.
For fastest worst-case settling over the three tested loads, choose
1.8 pF. Reviewing either survivor at 15 pF returns `outside_evaluated_set`.
Measuring that load gives **0.520297 dB** with 1.8 pF and **0.000380 dB**
with 2.4 pF. The coarse 1.8 pF transient returned `uncertain_settling`.
The refined run gave 61.184 ns. The AC violation is enough to reject
the edit independently. Inspect `points["15"].sampling` for the original
settling bracket in absolute seconds and the confirmation time.

## One more AC point

Try a load deliberately near the peaking boundary.

```sh
python3 "$amp" --mirch "$engine" --miller 1.8 --loads 14.8574 --output out/grid.json
python3 "$amp" --review out/grid.json --miller 1.8 --loads 14.8574 --extra
python3 "$amp" --mirch "$engine" --miller 1.8 --loads 14.8574 --extra
```

The original grid passes at 0.499944824 dB. Changing the grid invalidates
the saved verdict. One added sample at 11.4 MHz breaches the limit at
0.500057440 dB. Even two simulators agreeing on every requested sample
can miss a violation between them.

To check independently, append `--ngspice out/references/bin/ngspice-47` to
the four solve commands above using [ngspice 47](references.md).
The [reference](../examples/compensation/reference.py) uses the original
native netlist, its own operating point and AC sweeps, and last band entry
interpolated from a Gear transient with 50 ps maximum steps.
On solver revision `cbc5735` with these scripts, the 19 comparisons agreed
on every verdict. The largest differences were 1.3 fV in bias, 1.5 × 10⁻¹² dB
in peaking, 2.4 µHz in the sampled bandwidth and 10.3 ps in settling
(rounded up). Both engines use related BSIM4 equations. The synthetic cards,
one step direction and discrete samples leave process variation, continuous
peaks, receiver noise and silicon behavior open.

## Stop and hand off

For recovery, use `screen.plan()` to emit [study runner](../tools/study.md)
arrays and `screen.report(rows)` to read its ordered `show` objects.
Every slot must appear, including pending ones. An omitted, repeated,
misordered or changed request is rejected. The runner captures source
bytes and the full replies. The comparison JSON alone cannot replay a solve.

```sh
python3 "$amp" --miller 1.8 --loads 15 --plan > out/holdout.jsonl
python3 tools/study.py run out/holdout.db examples/compensation/amplifier.mi \
    out/holdout.jsonl --experiment rest --mirch "$engine" --commit-every 8
python3 tools/study.py show out/holdout.db | python3 "$amp" --miller 1.8 --loads 15 --read
python3 tools/study.py resume out/holdout.db --mirch "$engine" --commit-every 64
python3 tools/study.py replay out/holdout.db out/repeated.db --mirch "$engine" --commit-every 64
python3 tools/study.py show out/repeated.db | \
    python3 "$amp" --miller 1.8 --loads 15 --read --output out/repeated.json
```

Interrupt `run` after the database appears or let it finish. On one run
SIGTERM after 288 of 455 committed replies yielded `unknown`. Resume
completed 454 `ok` and one `incomplete` slot. Expect runner exit 1 for the
coarse uncertainty. Replay produced the same comparison JSON. The screen
also checks the archived inputs against its local circuit and model before
publishing the comparison. Keep those revisions with the script.
