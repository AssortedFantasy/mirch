# Five design decisions with compact devices

A 40 µA bias brings the amplifier back across 901 mV in 5.72 ns. It also
leaves the output at 898.908 mV after 60 ns. A first return within 8 ns
passes the original test. Staying inside 900 ± 1 mV would fail. These
synthetic examples separate the engineering decision, the measurements
used to make it and the success of the solve.

## Replay

From the repository root, the first two commands need only Python 3.10+
and the ordinary build. The third uses a different, Level-1 OTA model.

```sh
python3 bench/unfamiliar/check.py
python3 bench/unfamiliar/run_suite.py --mirch out/mirch --only pdn_ac
out/mirch run bench/unfamiliar/01_ota_recovery/ota_level1.mi
```

The full suite uses the [mixed model build](../../docs/models.md).
Point the flags at your [reference engines](../../docs/references.md)
and trusted BSIM-CMG 111.2.1
module. Each simulator is optional. For a reference-only replay, omit
`--mirch`. Xyce uses its built-in level 111.

```sh
python3 bench/unfamiliar/run_suite.py --mirch out/models/bin/solver \
  --osdi out/models/bsimcmg.osdi --ngspice out/references/bin/ngspice-47 \
  --ng-method gear --out /tmp/designs.json
python3 bench/unfamiliar/run_suite.py --ngspice out/references/bin/ngspice-47 \
  --xyce out/references/bin/Xyce-7.10.0 --osdi out/models/bsimcmg.osdi \
  --only strongarm sc_dummy --out /tmp/kickback.json
```

Use `--only` with one or more path fragments. Without `--ng-method`,
ngspice runs Gear and trapezoidal integration. Use `--step-scale .25`
to halve the reference step limit again. Mirch keeps the deck settings.

Use `--jobs 4` to exercise independent decks concurrently. Use the
default single job for timings. To compare machines, run the same
selection with `--mirch` and `--out` on each, then bring the reports
together and run

```sh
python3 bench/unfamiliar/compare_runs.py arm.json intel.json amd.json
```

The comparison checks deck digests, measurement sets, solver status,
units, absent crossings and the design decisions. It reports the largest
spread per unit and the individual values in argument order. A small
spread can still hide a common model error. Use the independent
predictions below. Executable and supplied OSDI digests in each new
report distinguish different builds. Older reports lack units and
input digests and need a fresh run.

Successful checks are silent. A failed solve, malformed or partial
reference, unexpected event status, or changed design outcome returns
nonzero after trying all selected cases. A design can deliberately miss
its spec. A successful solve of `ota_large_cc` has **no** falling 899 mV
crossing. The runner checks Mirch's `solve=ok`, `status=incomplete`,
the missing observation and exit status 1 together. The JSON keeps the
other results, with null for that crossing. A failed solve supplies no
measurements.

## What the circuits ask

All transients start at DC bias. Voltage differences follow probe order.
Supply current enters the positive terminal, so delivered charge is
the negative of each integrated source current. The reference values
below use ngspice 47 Gear at half the deck maximum step.

| Circuit | Decision | Reference outcome |
|---|---|---|
| [Miller OTA](01_ota_recovery/ota_base.cir) | After the falling input edge starts at 17.2 ns, does the output cross 901 mV by 25.2 ns? | Baseline 10.805 ns, 40 µA 5.722 ns, 800 fF compensation 23.784 ns after the edge. Only higher bias passes. |
| [StrongARM comparator](02_strongarm_kickback/strongarm_asym.cir) | Does a +4 mV input produce `v(outn,outp) > 0.4 V` at 450 ps? | 40 kΩ vs 1 kΩ resolves to −0.800 V. Both symmetric sources and raising the high-impedance capacitance from 2 to 30 fF yield +0.800 V. An unresolved bit is a separate failure. |
| [Sample and hold](03_switched_cap_sensor/sc_dummy_tuned.cir) | Does the buffered 50 fF hold node stay between 595 and 605 mV from 6 to 9 ns? | The bare switch and 2 µm dummy miss. The 2.2 µm dummy gives 596.151 to 603.903 mV. |
| [Package supply](04_package_pdn_prbs/pdn_low_esr_prbs.cir) | Do four drivers keep `v(vdd_die,vss_die)` between 1.08 and 1.32 V? | A single edge at 0.05 Ω ESR passes. Alternating data reaches 0.9134 and 1.4820 V. With 1.2 Ω ESR the range shrinks to 1.1129–1.2582 V. |
| [Mixed fabric](05_mixed_rc_fabric/generate.py) | Are the quiet low and high lanes at most 160 and at least 640 mV, respectively? | At 4 fF and one fin the extremes are 245.31 and 636.29 mV. At 0.6 fF and four fins they are 32.38 and 783.00 mV. The first lane-0 rising crossing moves from 1.24293 to 1.21463 ns. |

The comparator starts precharged and the sensor starts tracking 600 mV.
Measure the minimum **simultaneous** input difference over 100–250 ps.
With asymmetric sources it is −27.67 mV. Subtracting separate minima
gives −15.23 mV from different instants. The hold check includes interior
extrema as well as both endpoints.

The historical `prbs` filenames identify a deterministic alternating
burst with a 1.885 ns bit period and 60 ps edges. This experiment makes
no claim about a random sequence or a worst case. The coupled package
uses equal 1.5 nH inductors and controlled sources sensing the opposite
inductor voltage with gain −0.4. Differential loop inductance is
2 × (1.5 − 0.6) nH. At 265.26 MHz a separate series/parallel reduction
of the [AC circuit](04_package_pdn_prbs/pdn_ac.cir) predicts 53.81577233 Ω
at 1.85883798°, including both PCB bypass branches and 2 kΩ leakage.
The 1 A source points from return to supply. The reduction neglects the
reverse-biased clamp's tiny conductance and checks magnitude and phase
within 1e−7 Ω and 1e−7 degrees. The fabric uses synthetic pi sections
and four keepers. Its two variants change coupling and drive together.

## Public replay record

The 19 public inputs at `ee9fef8` include two AC checks and three small
nonlinear reproducers. The [driver](run_suite.py) checks the decision
and rounded control values. It records absolute differences for each
measurement where both engines succeeded. These differences are
diagnostic. Agreement on a decision alone cannot establish waveform
accuracy.

| Build or method | Completed | Failures | Peak child RSS |
|---|---:|---|---:|
| Mirch mixed build `ddd5f11` | 12/19 | DC on fast OTA and both fabrics. Transient Newton on all three package drives and the [two-device series-rail inverter](04_package_pdn_prbs/repro_series_rail.cir). | 12,012 KiB |
| ngspice 47 Gear plus AC | 19/19 | None at half step. | 40,192 KiB |
| ngspice 47 trapezoidal | 16/17 transients | [2.3 µm dummy](03_switched_cap_sensor/repro_dummy_2p3u.cir) stopped near 5 ns of 10 ns with exit status zero. | 32,512 KiB |
| Xyce 7.10.0 trapezoidal plus AC | 17/19 | Bare and tuned sensor traces stopped near 5 ns. | 72,192 KiB |

Compared with half-step Gear, completed Mirch cases differed by at most
0.063 ps on the OTA recovery crossing, 1.10 µV on input kickback and
6.56 µV on hold extrema. Xyce differed from Gear by at most 16.6 µV
on the differential rail extrema and 5.3 fs on the fabric crossing.
At quarter step, Gear lost the 2.3 µm sensor trace and trapezoidal
integration lost the tuned one. All completed design decisions persisted.
The [reference adapter](reference.py) uses the original looser fabric
tolerances for both ngspice methods. It checks every column, finite data,
time order and stop time before linearly interpolating samples, crossings,
window boundaries and trapezoidal charge. Narrow unsampled glitches can
still escape. Mirch and ngspice share compact-device equations.

Each row times a fresh process from reading its input through consuming
the results. GNU time, when installed, reports peak child RSS. The
reference route also writes and reads waveforms. Runs shared the machine.
These timings support diagnosis only. The suite does not compare reuse
or claim a simulator speedup.

## Why the mixed fabric reached the charge floor

After DC recovery, `148dd66` still rejected the coupled fabric at
110.057323 ps. A compact gate-to-drain curvature check kept subdividing
a disturbance even when the state interpolation check was already below
its budget. At a 0.389 attosecond step, the rounded KCL check measured
5.921 pA against 5.000 pA at `@Mbpb_3_6[source]`. That contact held
1.88e−24 C after cancellation among terminal charges with total absolute
magnitude 1.28e−15 C. One binary64 epsilon times that magnitude divided
by the SDIRK stage length was already 2.49 pA. Subdivision increases
this current uncertainty. Applying the Newton roundoff allowance to the
endpoint merely postponed failure by one step. Changing the history
factor on the same voltage difference alone stalled both fabrics later.

The [feedback guard](../../tests/transient/README.md#error-controls-and-failure-cases)
now tracks the recent accepted changes in all three terminal differences
at each compact gate. The absolute KCL check, Newton tolerances and
waveform error checks are unchanged. The
[eight-device case](../../models/mixed/README.md#feedback-around-a-resistive-rail)
covers the excessive step count at much lower cost.

```sh
python3 bench/unfamiliar/run_suite.py --mirch out/models/bin/solver \
  --osdi out/models/bsimcmg.osdi --ngspice out/references/bin/ngspice-47 \
  --ng-method gear --only fabric --out /tmp/fabric.json
```

| Mirch `7f1f4c9` | Accepted steps | Lane 0 crossing | Low victim maximum | High victim minimum |
|---|---:|---:|---:|---:|
| Coupled | 85,963 | 1.24292530 ns | 245.3158 mV | 636.2861 mV |
| Shielded | 89,638 | 1.21462379 ns | 32.3827 mV | 782.9970 mV |

Maximum differences from half-step Gear were 4.82 fs on the crossing,
2.95 µV on the victims and 4.05 aC on integrated supply charges. Both
runs took over 150 s under contention. The runner now allows 300 s
per solver by default. Override `--timeout` on slower machines.

On `98cd093` a single full replay with ngspice Gear passed all 19 checks.
The two fabric runs took 59.73 s and 73.86 s in Mirch and preserved the
decision for each victim. Host load differed between replays. Use
[paired runs](../../docs/experiments.md) for performance comparisons.

## Predicting the compact-model correction

The [SDIRK predictor](../../tests/transient/README.md#predicting-curvature-on-compact-model-circuits)
addresses a different cost than parallel device dispatch. In a profile
through 150 ps on the coupled input, stamping consumed about 44% of wall
time. Sparse solves including factorization took about 46%. Skipping one
late Newton iteration can save work in **both** places.

| Input and build | Steps / rejected | Newton iterations | Factorizations | Wall s | Peak KiB |
|---|---:|---:|---:|---:|---:|
| Coupled, public snapshot `5691704` | 86,694 / 2,569 | 522,508 | 254,898 | 73.56 | 15,896 |
| Coupled, with prediction | 86,667 / 2,611 | 382,305 | 114,652 | 53.16 | 15,832 |
| Shielded, public snapshot | 90,231 / 2,843 | 546,306 | 267,281 | 79.30 | 16,532 |
| Shielded, with prediction | 90,188 / 2,820 | 401,195 | 122,369 | 55.36 | 15,820 |

Both builds preserved both design decisions. Across these ten results,
each build differed from ngspice 47 Gear by at most 4.82 fs, 2.96 µV
and 4.05 aC. For the coupled circuit the predictor increased rejected
steps by 42. It changed the peak low-victim voltage by 0.20 nV and
the minimum high-victim voltage by 1.33 nV. These differences from the
previous solver are smaller than its disagreements with Gear.

Use the preceding fabric command separately for each combined build.
The table uses one cold process per row on a shared Linux x86-64 machine
with GCC 13.3 and ordinary Makefile flags. The runs were sequential
within each suite and overlapped other work. Compare the operation
counts before inferring a timing improvement. For repeated comparisons
including edits and a new topology, see the
[mixed buffer script](../../models/mixed/README.md#predicting-the-next-nonlinear-correction).
