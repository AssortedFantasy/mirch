# What does another compact predictor save?

On `634f444`, the 16-bit ASAP7 carry experiment took 6,973 accepted
and 47 rejected BDF steps. Each stage visited all 448 transistors.
A [directional predictor](../bsim4/workers.md#directional-prediction)
already avoids most model calls on the initial correction. Can we cut
the cost again by holding the idle cells still?

## Separate the model calls

Replay on an all-corners [ASAP7 kit](../../bench/asap7/README.md)
with the portable CMG 107 module.

```sh
export MIRCH_THREADS=1
python3 tests/linear/ripple.py --bits 16 --case timing --control tight \
  --method bdf --process out/process/asap7-corners --mirch out/mirch
```

In a separate instrumented run, time `team.run` in
[`evaluate_osdi`](../../src/osdi.cpp). Split counts by whether the
first task's `prediction->base` is set. Count `OsdiDevice::evaluate`
entries and calls to `api.eval` inside that function during each
dispatch. Exclude the initial unbound stamp and scalar calls outside
the team. This experiment used one thread and no paired BSIM4 team.

| Dispatch | Plans | Predictions | Exact requests | Model calls | Time |
|---|---:|---:|---:|---:|---:|
| Prediction allowed | 6,747 | 2,293,535 | 729,121 | 729,121 | 1.31 s |
| Physical only | 7,552 | 0 | 3,383,296 | 3,377,493 | 5.39 s |

Even eliminating **all** prediction-eligible dispatch work saves just
13.3% of the 9.81 s solve if everything else stays fixed. Only 5,803
exact requests hit a cache during the physical dispatches. A quiet
digital word still sees supply motion and capacitive coupling.

## Failed experiments

Each variant kept physical verification and the existing Newton and
integration thresholds. The baseline logged 14,300 whole-plan
evaluations including the first stamp. None of these trials ships.

* Hold node corrections below 10⁻¹⁶ V on the first Newton update.
  Reuse the task's physical stamp only on a bitwise bias match in the
  same derivative buffers. This raised evaluations to **21,030**.
  Even a tiny correction can matter across a contact. Screening by
  the column sum of `|G| + α|C|` times the proposed update instead,
  with a 10⁻¹⁵ A cutoff, restored 14,298 evaluations but gained
  essentially no exact reuse.
* For devices outside the predictor, ask OSDI for only F and Q and
  retain the previous G and C for the first correction. With all pin
  changes below 1 mV, the experiment avoided about 580,000 Jacobian
  requests but took 9.96 s against 10.11 s. With a 1 V cap it took
  19,770 evaluations. A derivative request count alone is a poor
  proxy for time spent evaluating the model.
* Multiply the directional displacement limit by six and the allowed
  mixed term by 64. Predictions rose to 2,446,630, yet extra Newton
  passes took the plan count to 15,540. Future attempts should track
  the cost of the next correction too.

## Targeting the build host

In a disposable checkout on Linux x86-64, compile the same verified
source with OpenVAF Reloaded v24.0.3mob at its default optimization
level 3. In [build107.py](build107.py) change only the `--target_cpu`
argument from `generic` to `native`. Use a separate output path.
This experiment requires a trusted build host. A host-specific module
can need instructions missing on another CPU. Keep the installed kit
and its digest intact.

```sh
source_dir=out/process/cache/asap7/module-sources
python3 models/osdi/build107.py "$source_dir/Xyce" "$source_dir/openvaf.tgz" \
  out/native107.osdi --local-build
make out/osdi-plan-test
out/osdi-plan-test out/native107.osdi 107
```

Append `--osdi out/native107.osdi` to the replay. Repeat with
`--bits 8 --case power` in place of `--bits 16 --case timing`.
Use `MIRCH_THREADS=1` and `MIRCH_THREADS=3`.
Mean wall times from two pairs in AB, BA order include deck generation,
launch, JSON parsing and measurement checks. They exclude compilation.
The single-thread trials ran alongside two other replays. The shared
machine and short sample limit timing claims.

| Case | One lane, portable → host | Three lanes, portable → host |
|---|---:|---:|
| 16-bit timing | 9.93 → 9.44 s | 8.18 → 7.56 s |
| 8-bit ramped power | 5.62 → 5.24 s | 3.63 → 3.48 s |

In a later three-lane pair the portable 16-bit timing case alone ran
in 6.24 and 6.59 s. Changing host load can dominate the choice of
compiler target.

The host build changed the timing trial to 6,971 accepted steps.
The ramped experiment's word settling time changed by 0.00184 fs
and its supply charge by less than 10⁻²⁴ C. With one thread and the
[skew test](../../tests/linear/skew.py) at standard controls, seeds
2, 9 and 10 passed the logic and charge checks. Measured voltages
differed by at most 13.5 nV between builds.

As a high-gain control, drive the [comparator](../../tests/bdf/compact.py)
at `small_signal` values 0.5 µV, 1 µV and 20 mV in both polarities.
At 25 °C with TT, FF and SS cards, BDF standard controls, both builds
gave the expected polarity in all 18 cases. The largest change was
146 nV at 90 ps, FF with 1 µV input. These tests exercise one
predictive model and compiler on one CPU. Keep the portable module
for cross-machine comparisons.
