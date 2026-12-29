# Hand a study to another worker

Use `python3 tools/study.py` on Linux with Python 3.10+ and SQLite. It stores
one ordered plan, the source bytes and the replies in a local SQLite file.
Use the smaller [live client](../docs/stream.md) for interactive requests
that need no recovery.

## Which filters reach 90% within 5 µs?

From the repository root, build with `make`, then try these cases.

```sh
cat >out/charge.jsonl <<'PLAN'
["nominal"]
["early", "dut.c=2nF", "--ask", "v2 = at(step.v(out), 2us)"]
["large", "dut.c=3nF"]
["wrong-unit", "dut.c=3s"]
PLAN
python3 tools/study.py run out/charge.db examples/filter.mi out/charge.jsonl --experiment charge
```

The planned order is also the export order. Each UTF-8 line gives a JSON
array of strings. Start with a unique, nonempty ID without whitespace,
then use [stream arguments](../docs/stream.md#line-protocol) after the deck.
Use separate strings for `--ask` and its measurement or `--experiment`
and its name. Each request starts from the frozen design. Omit newline,
carriage return and NUL characters. Plan errors prevent publication of
the database. A bad circuit edit receives its own reply.

Expect exit 1 for this example. The first two cases reach 90%. The 3 nF
case has no high crossing, yet its final voltage is about 811 mV. The
seconds override is invalid. Check the status and unit of each value
before including it in a decision.

```sh
python3 tools/study.py info out/charge.db
python3 tools/study.py show out/charge.db | python3 -c '
import json, sys
for line in sys.stdin:
    row = json.loads(line)
    answer = row["reply"] or {}
    high = answer.get("results", {}).get("high")
    print(row["case"], row["status"], high or answer.get("error") or row["problem"])
'
```

`info` shows counts, the original input paths, hashes and baseline
`check --record` metadata. `show` emits one JSON object per ID with the
original `args`, `status`, complete solver `reply`, count of recorded worker
`failures` and current worker `problem`. While running, rows reflect
commits visible when each was read. A pending row has a null reply.

## Replay a process sweep

Use the [ASAP7 example](../docs/pdk.md#run-one-design-at-several-corners)
with its three sections in one library. The study verifies the
[model-enabled executable](../docs/models.md) at `out/mirch`. Pass
the trusted ASAP7 module explicitly each time. For the bundled CMG 111
examples the solver selects and verifies its installed module.

```sh
cat >out/process-plan.jsonl <<'PLAN'
["slow", "process.section=ss"]
["fast", "process.section=ff", "pull_up.nfin=5"]
["default"]
PLAN
python3 tools/study.py run out/process-study.db out/fins/inverter.mi out/process-plan.jsonl \
    --mirch out/mirch --osdi out/fins/process.osdi
python3 tools/study.py replay out/process-study.db out/process-repeat.db \
    --mirch out/mirch --osdi out/fins/process.osdi
python3 tools/study.py show out/process-repeat.db
```

Read `reply.record.experiment.model_imports.process.section` for the
resolved selection on each valid row. Expect `ss`, `ff`, `tt` in that
order. Inputs required by a different section must already be present
in the captured snapshot. A section whose unique include files have
never been read needs its own live capture.

A section may omit a nested include. The runner checks every active file
against the frozen paths and hashes and keeps the ordered visits for each
selection. When a worker starts with fewer files, it can reopen the staged
deck to recover the full selection. The original files can stay offline.
For sectioned model libraries, `show` includes a `snapshot` on the first
row with the staged input identities and default import bindings. This lets a
[comparison](../docs/comparison.md#when-a-section-skips-a-file) verify the
plan even if the first reply used only part of the captured tree.

## Stop, resume or repeat

```sh
python3 tools/study.py resume out/charge.db --timeout 30
python3 tools/study.py replay out/charge.db out/repeated.db
```

- **Resume** retries pending IDs once. It leaves every committed answer
  intact, including `invalid`, `failed` and `incomplete`. The original
  source files and plan can be edited or removed. To evaluate changed
  inputs, use `run` with a new database.
- **Replay** starts a fresh study in another file from the same plan and
  archived inputs. Numerical history and timing can differ between fresh
  and reused workers. Check the methods and measurement statuses.
- **Run, resume and replay** exit 0 if all replies are `ok`, 1 for any
  solver issue in a fully answered plan, 2 for pending work or a host
  error and 130 for cancellation. Use `info` or `show` without a solver.
  Keep a new destination for each new study.

Use one writer per local database. On macOS keep the empty `.writer`
file beside the database. The OS releases its lock when a writer exits.
Symlinks resolve to the same writer lock. Avoid hard links.
Wait for the writer to stop before
copying. After a hard kill, run `info` in place first so SQLite can recover
any rollback journal. Keep the journal beside its database during recovery.
Treat the database, exports and working directory as private design data.
The runner creates mode 0600 databases. A hard kill may leave a private
`mirch-study-*` directory in the system temporary directory.

## What the runner verifies

- Use a trusted direct executable (`--mirch`, default `out/mirch`) and,
  if needed, a trusted `--osdi FILE` on each invocation. Repeat this option
  in the original order for multiple libraries. The runner compares
  SHA-256 digests. It never installs binaries or executes a path supplied
  by a study. Keep compatible system libraries available separately.
  Use trusted archives. The database has no signature against tampering.
- The unedited deck must pass `check --record` with the selected default
  experiment. Capture reads the exact files identified by Mirch and
  checks their hashes. A second check verifies the staged tree. Use
  relative includes and model paths, including for nested libraries.
  The runner checks the worker's recorded build, input hashes, arguments,
  measurement names and units. Invalid requests can fail before binding.
  Their evidence is the request, error and verified study snapshot.
- One streamed request is outstanding. A deadline of 120 seconds by
  default covers the pipe write and complete reply. Set `--timeout` to
  change this budget. The baseline checks have their own 120 s deadlines.
  Both output pipes are drained. The worker output limit is 16 MiB per
  reply or check. A diagnostic can include the last 8 KiB of worker
  stderr, potentially from earlier requests.
- On timeout, protocol error, worker death, `E_IO`, `E_SNAPSHOT` or
  `E_INTERNAL`, the case stays pending and a fresh worker takes the next
  request. An identity mismatch stops the run. Ctrl-C and SIGTERM stop
  the current worker group. SIGKILL bypasses cleanup and a solve can
  continue until the worker notices the closed pipe.
- By default each committed SQLite update acknowledges one ID. Use
  `--commit-every N` on run, resume or replay to group cheap cases.
  An interruption can repeat up to N computations in the open group.
  Each ID still has one result slot. Worker errors trigger an early commit.

Run `python3 tests/study/check.py out/mirch` for the interruption,
malformed reply, model edit and mixed-status checks.

## What extra source resistance costs

The [workflow check](../tests/study/workflow.py) asks for the largest
capacitor that reaches 90% within 5 µs across 930 through 1057 Ω in
1 Ω increments. Each setting tries 1, 2 and 3 nF plus a deliberate unit
error. Adding a 150 Ω series resistor reduces the largest passing choice
from 2 to 1 nF. At 2 nF, only the six settings through 935 Ω still pass.
The independent check uses `t90 = ln(10) (R + Rs) C` and the exponential
step response. Replay after deleting the deck and plan recovered every
original measurement exactly.

```sh
python3 tests/study/workflow.py out/mirch 1
python3 tests/study/workflow.py out/mirch 64
```

| Cases per commit | New study | Resume completed | Add 150 Ω | Replay original | Total wall |
|---:|---:|---:|---:|---:|---:|
| 1 | 9.54 s | 0.15 s | 9.80 s | 8.18 s | 27.69 s |
| 64 | 0.52 s | 0.15 s | 0.57 s | 0.44 s | 1.69 s |

One Linux run per setting, build SHA-256 starting `8b463552789e` with
the record interface of `f0f84d9`. Each stage includes export and
validation. The first generates the deck and plan. Filesystem caches
were warm and storage sync latency dominates the single-case cost.
Each database occupied 1,605,632 bytes. Largest child RSS stayed below
26 MiB. Across 512 requests per stage the maximum observed errors
were 2.55 × 10⁻²¹ s for available crossings and 3.34 × 10⁻¹⁶ V at 5 µs.
There were 128 invalid edits, 128 missing crossings before the edit and
250 after it. These are workflow timings on a small linear filter.
