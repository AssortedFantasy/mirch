# Paired corpus replay

Use a trusted synthetic ZIP and two native executables or installed
`bin/mirch` launchers. Python 3.10+ suffices. The ZIP is external.
The runner reads deck bytes directly and never extracts files, executes
archive scripts or grades against saved answers. This is a conservative
dependency filter, not a sandbox for hostile input.

```sh
python3 -m unittest discover -s bench/corpus
python3 bench/corpus/replay.py "$archive" --baseline "$old" --candidate "$new" \
    --jobs 18 --timeout 1.5 --output /tmp/paired.jsonl
python3 bench/corpus/report.py /tmp/paired.jsonl > /tmp/paired.json
python3 bench/corpus/tank.py /tmp/paired.jsonl
```

Run one case family with `--match 'tank_bdf_c3_'`. For longer retries
use `jq '.retry_timeout' /tmp/paired.json > /tmp/names.json` then repeat
the replay with `--members /tmp/names.json`, a new output path and
`--timeout 12 --jobs 6`. For timings select `.retry_cost`, use native
engines, one job and repeat three times. Compare per-engine median wall times.
The report is descriptive. Review losses and changed values before release.

Each pair alternates which engine goes first. Both get the original bytes
on stdin, one thread, default CLI analysis and `--mi` for checked input.
The first JSONL line records the ZIP hash, inventory, selection size,
budgets and both version records. Remaining lines retain all duplicate
paths, deck hashes, exit status, subprocess wall seconds and full JSON
responses. A timeout, signal, malformed JSON or inconsistent exit state is
distinct from a numerical failure. Successful scalar measurements are
compared by name, unit and sweep position, including available readings
in incomplete cases. The screen flags differences above both 1% of
the larger magnitude and 1e-15 in the reported unit. These are review
thresholds. They give no physical error bound. Auxiliary arrays such as
Fourier harmonics, stability metadata and unsampled waveforms need separate
checks. Specialized commands, edits, external models, scripts, reference
simulators and expected refusals in the original campaigns are outside
this replay.

## Local pre-release screen

P1–Zepto V4 master ZIP SHA-256
`ac5ab8cc1774737d2185a4b98a3013c4ef4e3f9b390e7825a7ff7e791706e806`.
At base `7ae62a1`, local GCC 13.3 release builds with compact models
reported engine SHA-256 prefixes `305b4d178c4e5f20` (0.1.0) and
`60d8d3f3f7dcfe71` (0.2.0). Of 19,192 entries, 1,897 were outside
`.cir`, `.sp`, `.mi`, 1 exceeded 1 MiB, 23 were empty or binary,
1,273 matched dependency or control markers (even in comments) and
1,642 repeated identical bytes within a dialect. The remaining 13,945
native and 411 checked inputs can include invalid and deliberately
adversarial decks. Byte uniqueness does not imply unique topologies.

| 0.1.0 to 0.2.0 | ok | incomplete | failed | invalid | timeout |
|---|---:|---:|---:|---:|---:|
| ok | 8545 | 2 | 86 | 0 | 13 |
| incomplete | 6 | 123 | 0 | 0 | 0 |
| failed | 559 | 3 | 1010 | 0 | 76 |
| invalid | 13 | 0 | 0 | 3308 | 0 |
| malformed | 0 | 0 | 0 | 6 | 0 |
| timeout | 202 | 0 | 15 | 0 | 389 |

The 86 new refusals were 74 `E_HB_ORDER` and 12 `E_GROWTH`.
Two open-gate BSIM4 transfer tests now report
[zero conductance](../../docs/native.md) instead of finite input resistance.
All 13 new timeouts after old successes completed successfully on retry
with the installed 0.2.0 launcher. Other timeouts remain unresolved.

Among shared successes, 11 decks took over 3× and at least 50 ms extra.
Nine took over 3× and over 1,000 extra linear solves. Across their union
of 17, serial repeats confirmed nine wall outliers, eight harmonic balance
and one closed-loop boost. `02_diode_clipper_hb.cir` went from 205 to
674 ms and `boost_closed_loop.cir` from 5.96 to 75.48 ms.
A changed solver or refusal can change the work. No throughput claim follows.

## Which voltage should we believe?

17,651 of 21,001 paired readings matched exactly. Twelve decks changed
a reading's status or unit. Forty readings on 28 decks crossed the drift
threshold. The largest relative differences included opposite signs at
20 µs in lossless cubic tanks. Extend the [existing tank
check](../../docs/history/bdf.md#how-long-does-a-nonlinear-tank-keep-its-energy)
across the 24 `tank_bdf_c3_ic*_rt*.sp` cases. For 1 µH, initial voltage
A, zero initial current and Q = (v + 0.5 v³) nC, energy in nJ is
v²/2 + 3v⁴/8 + 500 i². With v = A cos θ, this fixes i up to the sign
of sin θ. Integrate dt/dθ from dQ/dt = −i, then invert the elapsed time
modulo a period. `tank.py` checks two quadrature resolutions and emits
predicted and observed [V, A] pairs for this archive's specific decks.

All 48 candidate readings were closer to the independent predictions.
At 3 V and `rtol=1e-4` the predicted endpoint was −2.529447 V,
the old answer +1.699039 V and the candidate −2.496229 V.
Local tolerance still allows large accumulated phase errors. At 5 V
the candidate missed by 374 mV at `1e-4` and 96 µV at `1e-7`.
This check does not adjudicate the other changed cases.

## Recheck before 0.3.0

Compare the Linux x86-64 0.2.0 wheel to the model build at `758d3fd`
on the same 14,356 standalone inputs. With `--jobs 16 --timeout 2.8`,
9,446 successes repeated on the first attempt. All 12 old successes
that hit the time limit repeated with `--jobs 7 --timeout 16`. One
additional JFET area form parsed and solved. The screen left 311 cases
where neither solver answered within 2.8 s. These are outside the
initial comparison.

Two of 22,180 paired readings crossed the drift threshold. Both were
minima of a 100 Ω, 1 fF low-pass driven by a nonnegative trapezoid.
The initial voltage is zero. The nonnegative impulse response means the
true minimum is exactly zero. The earlier minima were −1.48 pV and
−3.37 fV. The new values are both zero.

An earlier candidate failed on a 1 fF tap between two transmission
lines. The [arrival tests](../../tests/line/README.md) now compare
against the analytic periodic peak and exercise an independent ramp
where the old timing error produced a plausible voltage.
