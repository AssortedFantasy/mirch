# Scripted edits on coupled interconnects

[Can one resistor rescue a quiet wire?](../ac/neighbor.md) uses the same
256 loads to test a 25 mV interference limit, with a
[comparison of ordinary batch and live reuse](../ac/neighbor.md#when-reuse-pays).

For a small design where the choice of event reverses a sizing recommendation,
see [Which transition changed?](which_transition.md).

A designer changes a termination and needs both far-end voltages, including
crosstalk, and the signed drive current at 1 kHz. Each result has six scalar
measurements. Each of the two interconnects has 1,000 series sections and
ground capacitance at every node. A third capacitor joins each corresponding
pair of nodes. The quiet line is grounded at its driver. One load stays fixed.
The other varies in both resistance and capacitance.

```sh
make
python3 bench/session/run.py --repeat 3 --ngspice out/references/bin/ngspice-47 \
    --xyce out/references/bin/Xyce-7.10.0
python3 bench/session/run.py --params --n 100000 --edits 8192 \
    --questions sweep --modes frozen --out out/session-large.jsonl
```

[External solvers](../../docs/references.md) are optional. Omit both
executable flags for a Mirch-only replay. The default output in `out/session.jsonl`
includes the command, hashes, dimensions, budgets, every answer and its signed
errors. The worker runs in a fresh Python interpreter per script. Wall time
includes interpreter startup, input generation, the child simulator, decoding
all measurements and transferring the results to the controller. Checking
against the independent formula runs outside the timer. GNU time reports peak
simulator RSS when available. The fallback uses child resource usage, which may
include the launcher. Worker RSS is separate.

* Cold runs ask one question. A sweep has 256 unique termination pairs.
  Topology runs add a bridge between the far nodes, then return to the original
  pair. The default Mirch scripts rewrite the same path and keep the batch alive.
* Fresh mode uses ordinary batch requests. Generic mode adds
  `--reuse --generic` with an explicit first deck and `-` on repeated requests.
  Live mode uses `--reuse` and verifies the named file on every request.
  Frozen mode uses `--reuse` and `-` on unchanged topology. With `--params`,
  Mirch varies two named deck parameters instead of editing device fields.
* ngspice uses KLU, one control block, `alter`, one AC point per case, and
  `destroy all`. Xyce uses one `.step data` table and CSV at 16-digit precision.
  External simulators reload for each distinct topology run.
* The reference diagonalizes the two lines into even and odd modes. Their
  per-section shunt capacitances are 10 nF/N and 16 nF/N. Each mode has a closed
  form for the Nth power of its two-port matrix. A final two-by-two boundary
  solve handles unequal terminations and the switched bridge. The script rejects
  any missing or nonfinite result and absolute errors above 10 nV or 1 pA.

## One local comparison

Three runs at 5d78c77 on a shared machine, median end-to-end milliseconds.
The RSS column is the largest simulator peak during sweeps. Warm time measures
the median client round trip after the first case. Other tasks shared the
machine and the order was fixed, so treat differences of a few ms cautiously.

| Method | Cold | Sweep | Topology | Warm µs | Peak MiB | Worst sweep error / budget |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fresh | 36.2 | 1447 | 80.0 | 4762 | 10.3 | 0.00109 |
| Generic | 37.9 | 816 | 84.8 | 2856 | 10.1 | 0.00109 |
| Live | 39.1 | 57.0 | 97.7 | 49.9 | 9.5 | 4.07e-8 |
| Frozen | 39.3 | 53.4 | 98.3 | 24.0 | 9.8 | 4.07e-8 |
| ngspice 47 | 67.0 | 6352 | 230 | — | 47.6 | 0.00298 |
| Xyce 7.10.0 | 132 | 942 | 645 | — | 77.3 | 0.000430 |

All cases met the specified budgets. Cold and topology runs expose a cost of
setting up the port response. There is no speed benefit over fresh Mirch
there. On one 100,000-section run, 8,192 named parameter pairs took 2.54 s
including startup, input generation, parsing and result consumption. Peak
simulator RSS was 517 MiB and the maximum error was 8.81e-8 of budget.

## Why a repeated edit can avoid a network solve

For passive RC meshes, the session retains source terminals, all edited
endpoints and queried nodes. Solve the interior once for each terminal unit
voltage. Call the matrix of these extensions P. The port admittance is
`Pᵀ Y P`, using a plain transpose for complex AC. Summing branch voltage products
avoids a cancellation between large admittances on a long resistive path.
The first-order error from interior solution error cancels by KCL. For
interior residual matrix R, the remaining error is `Rᵀ Yᵢᵢ⁻¹ R`.

After a rotation by minus 45 degrees, the Hermitian part of the RC operator
is a real conductance network with edge weights `|y|/sqrt(2)`. The total
resistance of a grounding forest bounds the largest voltage from a unit
current injection. Mirch uses this bound with the measured residuals, an
arithmetic allowance and a separate compact solve check. The arithmetic allowances
are estimates. Unsupported models, near-zero phase or
insufficient accuracy fall back to the ordinary analysis. The compact solver
supports up to twelve non-ground ports and eight distinct edited devices per request.
Its retained response is independent of interior size. Temporary storage
during setup includes one sparse factorization and the extension columns.

The session stores a single deck snapshot, including all its source bytes and
the bound circuit. A fresh file or a parameter affecting analysis controls
invalidates the response. A small direct edit can change the port system with
no further work on internal nodes. Use `python3 tests/session/check.py out/mirch`
for independent small-mesh solves, malformed changes, instance priority,
live-file invalidation and returns to a previous circuit.

The same tests check opposing current sources in both DC and AC. A 1 A
pair and a 10⁻²⁰ A pair cancel, leaving 10⁻⁴⁰ A through 10³⁵ Ω. The
cached solve used to give zero instead of 10 µV. A residual check cannot
detect a drive lost in the sum that defines the equations. The port solve
now preserves cancellation tails during assembly just like the full solve.

## An undo that used to change the answer

A 1 V AC source drives 100 Ω, two 2 nΩ resistors in parallel, another
100 Ω, then a 1 kΩ termination to ground. Increase the termination by 1 mΩ.
The output must increase, since it equals `R/(R + 200 + 1e-9)` volts.
The original session used the ordinary AC solver on the first request, then
a port response for both the edit and the undo. Despite matrix backward errors
below 1e-16, its answers were 0.833334790330, 0.833333472220 and
0.833333333331 V. The initial apparent drop of 1.318 µV was actually a rise
of 139 nV. Undo changed the starting answer.

The session now chooses its response from the current edits, including an
empty edit set. Adding earlier edits to that set was tempting for speed, but
can alter the floating-point problem and even determine which solver runs.
The independent divider test in [ports.py](../../tests/session/ports.py) checks
the sign, accuracy, undo and reorderings. Reproducible individual answers still
do not establish a small difference. Comparisons need their own error analysis.

## What does the Python client cost?

```sh
python3 bench/session/run.py --n 1000 --edits 4096 --repeat 5 \
    --modes client client-record --out out/session-client.jsonl
```

Both modes use [the Python client](../../docs/stream.md#use-ordinary-python)
and open a new study on each topology change. The second also requests
and checks the build, source hashes, edits and bound measurements on
every case. The script records client source hashes alongside the solver
hash. It checks all six readings against the same independent formula.

Before the change, a warm unrecorded edit took 47 µs from Python, of
which Mirch reported 3 µs internally (medians of per-sweep medians).
Reusing the poll set and JSON decoder and trying the first nonblocking
write immediately gave the following script medians in milliseconds on
a shared Linux host. Five paired trials alternated which client ran first.

| Client | Cold | 4,096 edits | Add bridge and undo |
|---|---:|---:|---:|
| Previous | 47.27 | 277.86 | 70.57 |
| Reused setup | 48.81 | 218.93 | 70.60 |
| Previous with records | 93.21 | 601.49 | 205.68 |
| Reused setup with records | 94.13 | 562.23 | 207.26 |

With a single solver (SHA-256 prefix `78f1fdf00090`), every reading
matched between clients. Worst error used 4.07 × 10⁻⁸ of budget.
The sweep ranges were 256–349 and 192–225 ms, or 601–651 and
548–577 ms with records. Cold and topology runs showed no clear gain.
Linux reported peaks of 22 MiB for simulator children and 103 MiB
for Python workers including inherited pages, rounded up. These modes
use child resource usage directly. The transport source hash prefixes
were `ace3ec3a59ea` and `7ccda1da26ac`. This measures the cost of
asking small questions repeatedly, with no change to the AC solver.

## What if the next 32 edits are already known?

```sh
python3 bench/session/run.py --n 1000 --edits 4096 --repeat 3 \
    --modes client client-batch client-record client-batch-record \
    --out out/session-forward.jsonl
python3 bench/session/run.py --n 1000 --edits 4096 --repeat 3 \
    --modes client-batch-record client-record client-batch client \
    --out out/session-reverse.jsonl
```

[Grouped requests](../../docs/stream.md#ask-independent-questions-in-groups)
keep the solver busy while Python sends edits. Each chunk is consumed
together, so the benchmark omits individual round trips for grouped runs.
One solver still processes the same edits in order. A topology change opens
a new study even if the previous chunk had only one item.

Six paired trials on a shared Linux machine gave these whole-script
medians in milliseconds. Solver build `419466ce2ab6` included the BSIM4 reversal fix
and the Python transport hash prefix was `b42947fc1137`.

| Requests | Cold | 4,096 edits | Add bridge and undo |
|---|---:|---:|---:|
| Single | 46.98 | 204.51 | 69.93 |
| Groups of 32 | 47.22 | 154.55 | 69.79 |
| Single with records | 94.97 | 539.15 | 209.57 |
| Groups of 32 with records | 94.70 | 490.70 | 210.23 |

All 72 scripts passed. Every reading matched across modes and trials.
Worst error used 4.07 × 10⁻⁸ of budget. Linux reported peak RSS of
22 MiB for Mirch and 108 MiB for Python including inherited pages,
rounded up. Sweep times ranged from 192–217 ms for single requests
and 153–174 ms in groups. With records the ranges overlap at 513–578
and 476–521 ms. The gain depends on having many independent edits and
a cheap solve. Cold and topology timings show no clear change.
