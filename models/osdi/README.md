# BSIM-CMG 111.2.1 via OSDI

For the predictive ASAP7 FinFET cards, use the
[BSIM-CMG 107.0.0 build and reference tests](../../bench/asap7/README.md).
The same solver accepts either version with its matching module.
For two OSDI libraries in a single circuit, try the
[FinFET driver and Verilog-A receiver clamp](../../bench/hetero/README.md).

The [bias point](bias.cir), [stacked sheets](sheets.cir) and [inverter](inverter.cir) exercise the
UC Berkeley BSIM Research Group's BSIM-CMG model. These decks use synthetic
device parameters. They test simulator behavior without predicting a
particular process.

## Build the optional solver and model

Set `XYCE_SOURCE` to a [Xyce source tree](https://github.com/Xyce/Xyce/tree/a592a42ae7472151d1c8e3bca0ca62d27476f2f3)
at `a592a42ae7472151d1c8e3bca0ca62d27476f2f3` and `NGSOURCE` to an
[ngspice 47 source tree](https://ngspice.sourceforge.io/gitaccess.html)
at `a80f6e3e95d51534905b1f23410a951802666656`. Mirch only uses the
ngspice OSDI interface header. Neither simulator needs to be built to run
Mirch.

These commands use GNU/Linux x86-64 and
[OpenVAF Reloaded v24.0.3mob](https://github.com/OpenVAF/OpenVAF-Reloaded/releases/tag/v24.0.3mob).
The compiler reports an unknown build version. Check the archive hash
before running it. Execute from the project root.

```sh
set -e
make -j4 osdi NGSOURCE="$NGSOURCE"
archive=openvaf-r-v24.0.3mob-linux-x86_64
curl -fL "https://github.com/OpenVAF/OpenVAF-Reloaded/releases/download/v24.0.3mob/$archive.tar.gz" -o out/openvaf.tgz
echo '4567e391cbfb5b133a88106f412cb8c296074ed3d68e9a2e29469e064a91ac8f  out/openvaf.tgz' | sha256sum -c -
tar -C out -xzf out/openvaf.tgz
python3 models/osdi/build.py "$XYCE_SOURCE" "out/$archive/bin/openvaf-r" out/bsimcmg.osdi
out/mirch-osdi --osdi out/bsimcmg.osdi models/osdi/bias.cir
out/mirch-osdi --osdi out/bsimcmg.osdi models/osdi/sheets.cir
out/mirch-osdi --osdi out/bsimcmg.osdi models/osdi/inverter.cir Mp.nfin=9
```

**Only load a trusted local library.** The CLI flag loads native code
into the simulator process. Descriptor checks happen after loading.
A deck cannot request a library. Pass a path containing a slash, such
as `./bsimcmg.osdi`. The raw `out/mirch-osdi` target needs the explicit
option. The [model installer](../../docs/models.md#pin-a-build-on-a-trusted-host)
also builds an `out/mirch` that loads its pinned level 111 module on demand.

[build.py](build.py) checks the eight input hashes from
`utils/ADMS/examples/BSIM-CMG_111.2.1_06062022/code`, removes a single
Xyce-specific ADMS annotation from the module declaration in a temporary
copy and compiles with `--target_cpu generic`. See the upstream
`README_Xyce` there for the Xyce model changes and
`utils/ADMS/examples/BSIM-CMG_111.2.1_06062022/LICENSE.txt` for the terms
of this version. See [third-party notices](../../THIRD_PARTY.md).
The source and compiled model stay outside version control.

## Cards and behavior

```spice
.temp 27
.model nf nmos (level=111 rdsmod=1 rgatemod=1 rgext=5)
M1 d g s e nf l=30n nfin=2
```

Use `nmos` or `pmos` for polarity. The four electrical pins are drain,
gate, source and substrate. Specify positive length in meters and a positive
real fin count. They default to 30 nm and 1. Use numeric model parameters
by descriptor name, with integer values where required. Omit TYPE, set
SHMOD and NQSMOD to zero or omit them. Operating temperature is in degrees
Celsius and defaults to 27. Model GMIN is 1 pS. Unknown fields, wrong scope,
failed bounds checks and unexpected model layouts are errors.

Shared geometry on the model card can include `TFIN`, `FPITCH`, `D`,
`TGAA`, `TSUS`, `HPFF`, `WGAA` and `NGAA`. The Xyce model allows these
on a card. Mirch passes them to each OSDI instance. The
[stacked-sheet example](sheets.cir) uses `GEOMOD=5`, three sheets per
stack and two stacks. It draws 155.191902335 µA.

Use `--inspect` with the same library and deck to see the selected
`level`, `version`, numeric card fields, effective device geometry and
private node names. At `RDSMOD=1 RGATEMOD=1 RGEXT=5` the example M1
has private voltages `@M1[di]`, `@M1[si]` and `@M1[ge]`.

The [bridge](../../src/osdi.cpp) supports the pinned OSDI 0.5 module
`bsimcmg_111`, isothermal quasi-static operating point, AC and transient
analysis. It requests current, charge and their two Jacobians at the
same bias. It merges the model's ideal shorts before creating remaining
private voltage unknowns. Each lane shares scratch storage per card,
polarity, length and fin count at the circuit temperature. It stamps
only derivative positions present in the structural Jacobian after node
collapse. Mirch owns the accepted state history. A 2 V Newton step could leave a saturated 0.8 V inverter
alternating across both rails. Mirch limits the differential voltage
update on each CMG device to 0.25 V during DC iteration.

## Stationary noise

Run `--osdi FILE noise AC_DECK --input SOURCE --contributors` with a
trusted module. Mirch evaluates the noise variables at the same DC
bias as the small-signal Jacobian. Each descriptor slot supplies a
current spectrum via `load_noise`. The trailing zero-based index in
names such as `M1.id[1]` distinguishes repeated labels in a module.
Shorted paths disappear after node collapse. CMG 111 and PSP explicitly
orient their flicker powers with the sign of the intrinsic drain voltage.
Mirch undoes this sign before checking for negative spectra. CMG 111
retains the correlated-noise auxiliary node for `tnoimod=1`. For
[PSP103VA](../../bench/ihp/README.md) the `NOII` flow equation gives
one coherent injection through its column of the device Jacobian.
See the [noise comparison](../bsim4/README.md#stationary-device-noise)
for the tested modules and frequencies.

## Validation

Set `NGSPICE` to an ngspice 47 executable built with OSDI and `XYCE` to a
Xyce 7.10.0 executable with its ADMS level 111 model. ngspice shares the
same OSDI file. Xyce uses its own ADMS-generated device implementation.
Both use the same published equations.

```sh
c++ -O2 -std=c++20 -pthread -DMIRCH_OSDI -Isrc -I"$NGSOURCE/src/osdi" \
    src/osdi.cpp models/osdi/device.cpp -ldl -o out/check-osdi
out/check-osdi out/bsimcmg.osdi
python3 models/osdi/check.py out/mirch-osdi out/bsimcmg.osdi "$NGSPICE" "$XYCE" --report
```

- [Direct checks](device.cpp) cover 36 biases spanning both polarities,
  both orientations, three temperatures and all three RDSMOD values.
  They check current and charge conservation, every local G and C entry
  against centered differences at 10 and 5 µV, repeat setup and replay
  after changing bias. The gate checks cover both tunneling selectors
  individually, together and disabled.
- [Circuit checks](check.py) compare every terminal's signed source
  current under DC and 1 GHz unit gate excitation. The eight cases cover
  −40, 27 and 125 °C, fractional NFIN, reverse bias and private contact
  and gate nodes. Three cases change the geometry to a triple gate, a
  cylindrical gate and stacked sheets. Maximum absolute discrepancy was 2.78 × 10⁻¹⁷ A. At
  the [two-fin bias point](bias.cir) the transistor draws 55.468390012 µA
  and the source reports the negative of this value.
- The 0.8 V inverter drives 1 fF. Its three cases vary PMOS fin count and
  include a circuit with six hidden voltages. The test compares both
  0.4 V crossings, extrema and signed integrated supply current. Budgets
  are 0.1 ps, 0.5 mV and 0.005 fC. Each simulator must refine within
  one fifth of those limits. Mirch halves its maximum step and tightens
  tolerances. The reference engines halve their step cap from 0.2 ps
  to 0.1 ps. The largest differences between baseline Mirch and either
  refined reference were 0.133 fs, 5.31 µV and 0.000184 fC, rounded up.
  These are observed differences on these decks, without a certified error
  bound or speed claim.

Xyce warned and ignored `.temp` in the bias fixture. The check uses
`.options device temp=...` and rejects Xyce warnings. ngspice 47
reported a timestep failure at the first ramp for the six-hidden-node
inverter with 10⁻¹⁶, 10⁻¹⁵ and 10⁻¹⁴ A current tolerances. That reference
uses 10⁻¹³ A at both time resolutions. The nine-inverter chain also
failed at 10⁻¹⁶ A and uses 10⁻¹³ A. Other ngspice transients keep 10⁻¹⁶ A.
Omit `--report` for quiet checks.

## When repeating a device evaluation is optional

[Count actual model calls on a 16-bit carry chain](quiet.md) for a
moving supply, failed prediction strategies and a host-specific build.

[replay.py](replay.py) generates a bank of 4,096 identical transistors.
It varies how many distinct ideal gate drives are interleaved across the
bank. Each script starts a fresh process, measures 1 GHz drain current,
changes one gate voltage, restores it, then adds a transistor and a new
gate supply. The timer covers deck generation through reading the four
complex results. The check also regroups transistors by gate outside the
timer. The two orders must agree within 10⁻¹² relative or 1 fA absolute.
An optional previous binary must match all ungrouped results exactly.

With a single cached stamp, interleaving just two gate voltages made every
device miss. The new bridge keeps the most recent stamp and a 16-set,
four-way cache per shared geometry. It allocates individual stamps only
after a tag repeats. A hit requires a bitwise match on every voltage,
including private nodes. Hash collisions can cost a model call.
There is no tolerance on cache keys. Cache lifetime ends with the solve.

Store one pair of conductance and charge derivatives per distinct local
Jacobian position after ideal shorts. All descriptor entries that collapse
onto a position keep pointers to the same pair, preserving accumulation
order. Allocation happens before publishing the pointers. Every new
bias clears every pair, including positions whose last value was zero.
The prepared plan checks global matrix coordinates once and records a
one-byte index plus two one-byte local coordinates per pair. The
[Newton predictor](../../docs/history/transient.md#predicting-quiet-compact-devices)
uses the coordinates for tied pins. It never inserts approximations in
the exact cache. For CMG 107 with all contacts,
the Jacobian payload shrinks from two 14 × 14 arrays (3,136 bytes) to
40 pairs plus one absent-entry slot (656 bytes).

A five-repeat run pinned to one logical CPU gave these median script times
in milliseconds. GNU time reported peak child RSS below 13 MiB throughout.
Each version completed all cases. The comparison is between versions of
Mirch on a synthetic repeated-bias circuit. Distinct gate voltages can
exhaust the cache, as the last row shows.

| Gate biases | One stamp | Bounded reuse |
|---:|---:|---:|
| 1 | 30.2 | 30.2 |
| 2 | 160.2 | 30.3 |
| 8 | 157.9 | 30.1 |
| 32 | 156.5 | 31.8 |
| 128 | 155.2 | 154.0 |

Run after the OSDI build with GNU time available at `/usr/bin/time`.
For the comparison, set `PREVIOUS` to the previous solver binary built
with the single-entry bridge from revision
`a581571` and set `CPU` to an available logical CPU. Alternate binary order
between repeats. Omit the baseline argument for a standalone replay.

```sh
python3 models/osdi/replay.py out/mirch-osdi out/bsimcmg.osdi
taskset -c "$CPU" python3 models/osdi/replay.py out/mirch-osdi out/bsimcmg.osdi \
    --baseline "$PREVIOUS" --report
```

### How much does the local Jacobian cost?

The packed layout should matter most when many geometry and bias
combinations stay cached. Try 128 different fin counts, spaced by
1/128 from 2 to just under 3. Each geometry sees a complete gate cycle.
At 128 biases the 4,096-device bank fits only 32 geometries.

Use the same combined build before and after packing and a trusted
CMG 111 module. Five alternating pairs on one logical CPU gave these
median script times and peak child RSS with GCC 13.3 at `-O3` on shared
Linux x86-64. All four complex measurements matched exactly between
builds. The grouped controls passed too.

```sh
taskset -c "$CPU" python3 models/osdi/replay.py "$candidate" "$OSDI" \
    --baseline "$baseline" --geometries 128 --report
```

| Gate biases | Fin counts | Median ms, dense → packed | Peak KiB, dense → packed |
|---:|---:|---:|---:|
| 1 | 128 | 51.49 → 52.44 | 18,756 → 18,836 |
| 2 | 128 | 42.81 → 39.37 | 19,984 → 19,132 |
| 8 | 128 | 54.55 → 49.63 | 22,796 → 19,928 |
| 32 | 128 | 135.83 → 100.86 | 32,872 → 22,124 |
| 128 | 32 | 112.64 → 109.79 | 16,968 → 16,412 |

The 32-bias case got faster in all five pairs. With one bias the last
stamp alone suffices. There is little cache storage to save there.

For a connected transient, double-check the effect of changing the
load on bit 7 in the [ASAP7 multiplier](../../bench/pdk/MULTIPLIER.md).
Export `ASAP7` as in that guide. Replay both decks on both builds.

```sh
run=$(mktemp -d)
MIRCH="$candidate" python3 bench/pdk/multiplier.py tran --b 15 --controls trial \
    --emit "$run/decks" --report "$run/trial.jsonl"
deck="$run/decks/u4-7-15-trial.cir"
sed '/^Cload7 /s/ 2f$/ 5f/' "$deck" > "$run/edited.cir"
taskset -c "$CPU" /usr/bin/time -f '%e %U %S %M' "$candidate" \
    --generic --profile --osdi "$ASAP7/process.osdi" "$run/edited.cir"
```

Both loads preserved 105 → 120. At 2 fF bit 6 settled last at
212.23220 ps. At 5 fF bit 7 settled last at 213.68706 ps. All 57
measurements and non-timing solver statistics matched between builds
on each deck. One pinned pair per load took 29.47 → 27.99 s and
26.88 → 26.58 s respectively, from CLI launch through JSON output.
Two unrestricted pairs per load gave mixed wall times (9.87–11.36 s
for the first pair on each deck, 11.32–11.94 s for the second).
Peak CLI RSS across these parallel trials fell from 16,892 to
14,024 KiB. Almost every bias still needed a model evaluation.
These runs support a memory saving, with no consistent parallel
transient speedup.

## Connected switching chains

The [prepared transient plan](../../src/compact_team.hpp) evaluates CMG
devices into disjoint derivative ranges, then adds terminal currents and
charges in circuit order. All lanes use the same scalar evaluator. A hit
requires exact voltages on every private and external pin. No tangent
approximation enters a Newton residual. Failures return in device order.
Remapping a region can put a mutable handle in two lanes. That plan runs
serially. OSDI and BSIM4 use the same
[automatic dispatch](../bsim4/README.md#worker-dispatch), including
[combined teams](../mixed/README.md#worker-dispatch). A small plan
starts serially. Set `--threads N` or `MIRCH_THREADS` to override the
timing probe and limit the team including the caller.

A lane owns a range of devices with private model handles and caches.
The caller evaluates lane zero. Each remaining lane goes to the first
thread that claims it, including the caller once it finishes its own
range. A late worker can sleep through a whole dispatch. The caller
waits for every claimed range to finish before collecting the results.
Slow dispatches trigger a temporary return to serial evaluation.
Build with `-DMIRCH_OSDI_THREADS=1` to disable workers.

[Plan checks](plan_test.cpp) alternate scalar stamps and worker evaluations
across a large gate step. A prototype updated G and C through the module's
permanent pointers while leaving the previous voltage and current cached.
At a repeated 0.8 V gate bias it returned 48.378 µA again but 18.7 pS of
transconductance in place of 309 µS. The check compares all I, Q, G and C
bits against scalar evaluation, including private nodes, alternating output
buffers, simultaneous failed devices, recovery and region reordering.
A 257-transistor bank exercises uneven ranges, including failures in
the first and last range.

[The script](plan.py) times deck generation through JSON consumption for
eight connected inverters with resistive gate and contact nodes, a fin-count
edit, a return to baseline and a ten-stage topology. Five alternating
repetitions on a shared 16-core Linux x86-64 host gave these medians and
peak child RSS. The serial control was `ddd5f11` restricted to one CPU.
The worker build was `d74a74c`, before the gate-path change below.
Every measurement, status and non-timing statistic matched. These timings
include contention and do not predict the cost on a saturated machine.

| Mode | Wall seconds (range) | CPU seconds | Peak KiB |
|---|---:|---:|---:|
| Serial | 1.082 (0.845–1.389) | 0.89 | 7936 |
| Workers | 0.513 (0.399–0.527) | 1.60 | 8192 |

Run from the project root. On Linux the script uses `taskset` to select
one CPU for the serial comparison, and `--report` requires GNU time. Supply
`--baseline PATH` to compare a separately built serial control with
the same integration policy.

```sh
make -j4 out/osdi-plan-test NGSOURCE="$NGSOURCE"
out/osdi-plan-test "$OSDI"
# Also exercise the prediction path with the separate 107 module.
out/osdi-plan-test "$ASAP7/process.osdi" 107
python3 models/osdi/plan.py out/mirch-osdi "$OSDI" --report
```

### Two 192-device plans

A serial threshold based only on device count would also disable workers
for an active chain. Compare one 96-stage chain with twelve copies of an
eight-stage chain. All copies share ideal supply and input sources, so the
second output should cross at the single-copy time and total supply charge
should scale by twelve. The copies crossed at 147.421982 ps, within 8 as
of one copy. Supply charge was −95.253092 fC versus −95.253301 fC from
multiplication, within 2.2 ppm.

Three rotating trials per circuit isolate the scheduler change with
CMG 111 on shared Linux x86-64.
Wall time starts before CLI launch and ends after JSON decoding. CPU time
and peak child RSS are from GNU time. All measurements and non-timing
statistics matched exactly across schedules for each deck.

| Circuit | Build and setting | Median wall ms | Median CPU ms | Peak KiB |
|---|---|---:|---:|---:|
| 12 copies | `23a2f1d` | 230 | 590 | 11008 |
| 12 copies | Revised, automatic | 159 | 150 | 10752 |
| 12 copies | Revised, one thread | 163 | 150 | 10752 |
| 96 stages | `23a2f1d` | 297 | 720 | 12032 |
| 96 stages | Revised, automatic | 348 | 840 | 11776 |
| 96 stages | Revised, one thread | 486 | 480 | 11264 |

The new schedule saved CPU on the copies. On the long chain it beat
forced serial execution and lost to the old schedule. Wall ranges overlapped
(286–398 ms old and 324–394 ms new). A long run of cache hits can delay
worker startup through an edge. Host load can change the timing decision.
Use `--threads 4` to try immediate dispatch on a small active chain.

To replay, set `old`, `new` and `OSDI` to the two combined builds and
the same CMG 111 module. Generate decks once, then rotate the three runs.

```sh
python3 - <<'PYTHON'
from models.osdi.activity import deck
from pathlib import Path
Path("out/active.cir").write_text(deck("active", 96))
Path("out/single.cir").write_text(deck("active", 8))
Path("out/copies.cir").write_text(deck("copies", 96))
PYTHON
for deck in out/single.cir out/copies.cir out/active.cir; do
    /usr/bin/time -f '%e %U %S %M' "$old" --osdi "$OSDI" "$deck"
    /usr/bin/time -f '%e %U %S %M' "$new" --osdi "$OSDI" "$deck"
    /usr/bin/time -f '%e %U %S %M' "$new" --threads 1 --osdi "$OSDI" "$deck"
done
```

### Activity and CPU cost

How soon should workers start, and how long should they spin between
stamps? [activity.py](activity.py) compares the two circuits above, a
bank with only one active chain and a bank with an extra 1 aF per copy
index on every load. Each measures supply charge, so even the identical
copies require the full solve. The active chain saves all stage voltages.
Each run must match all results and non-timing statistics of its control.

```sh
for clients in 1 4; do
    env -u MIRCH_THREADS python3 models/osdi/activity.py "$old" "$new" "$OSDI" \
        --clients "$clients" --repeat 6 >"out/activity-$clients.jsonl"
done
```

With at least 16 devices per lane on average, workers now sleep after
512 polls and [automatic dispatch](../bsim4/README.md#worker-dispatch)
samples shorter windows. The table sums wall and child CPU seconds
over four cases, alternating the two builds. The control is `02fcbc4`.
Each shared Linux VM used four vCPUs. Wall time includes deck generation,
CLI launch and JSON decoding. CPU seconds sum all simultaneous children.

| CPU | Repetitions | Clients | Wall s | CPU s |
|---|---:|---:|---:|---:|
| Zen 5 | 6 | 1 | 4.203 → 4.197 | 7.944 → 6.518 |
| Zen 5 | 6 | 4 | 6.634 → 6.686 | 24.258 → 23.720 |
| Neoverse V2 | 3 | 1 | 5.239 → 5.191 | 6.593 → 6.573 |
| Neoverse V2 | 3 | 4 | 6.308 → 6.344 | 24.977 → 24.997 |

The strongest result is less CPU time on Zen 5 with one client. Some
individual solves got slower. Under contention the long chain's median
went from 262 to 277 ms, while the mismatched bank went from 168 to
164 ms. A separate three-repeat Zen 5 pass took 1.8% more wall and
12.5% less CPU with one client. At `--stages 512` two repetitions took
0.7% more wall and 5.9% less CPU. The timings do not establish a general
latency improvement.

### When a worker wakes up late

If two threads share one CPU, the caller can finish several ranges in
the time it takes a worker to wake up. We predicted that letting the
caller take unclaimed ranges would matter most under contention. The
risk is a missed or duplicated stamp when a worker sees a new voltage
buffer. Compare every result and non-timing statistic across sessions
and builds, including the geometry edit and topology change above.

Use two combined builds with identical flags and CMG 111. The candidate
changes compact-model dispatch and the OSDI team threshold relative to
`cbc5735`. With `--clients`, both builds use workers.
Choose any two allowed CPUs for the shared runs.

```sh
python3 models/osdi/plan.py "$candidate" "$OSDI" --baseline "$baseline" --clients 1 --report
taskset -c 6,7 python3 models/osdi/plan.py "$candidate" "$OSDI" --baseline "$baseline" --clients 3 --report
```

Five alternating pairs per row on a shared 16-core Linux x86-64 host,
GCC 13.3. Wall time covers all sessions from generation through JSON
checks. CPU seconds sum the solver processes. Peak RSS is the largest
single solver in KiB. All checks agreed.

| Sessions and affinity | Median wall s, before → after | Median CPU s | Peak KiB |
|---|---:|---:|---:|
| One, all CPUs | 0.486 → 0.478 | 1.88 → 1.78 | 8960 → 8704 |
| Three, CPUs 6 and 7 | 2.121 → 1.786 | 4.04 → 3.36 | 8704 → 8704 |
| Three, CPUs 0 and 1 | 1.600 → 1.179 | 2.84 → 2.28 | 8704 → 8704 |

All ten two-CPU pairs finished sooner with the new dispatch. The single
session went both ways. These small decks only use two or four lanes.

For the larger OSDI team, replay the 432-transistor ASAP7 multiplier
with its TT process and RVT schematic cells. Set `ASAP7` to the prepared
process directory and use a fresh report path for each build and run.

```sh
MIRCH="$candidate" python3 bench/pdk/multiplier.py tran --b 15 --controls trial --report "$report"
```

Predict 7 × 15 = 105 followed by 8 × 15 = 120. All 24 trial runs
below matched both words. Bit 6 entered its final band last at
212.2321605 ps. Signed supply charge was −42.7236828 fC. All 57
measurements and every non-timing statistic agreed, including 8,178
steps and 120 rejections. In a separate baseline probe, counting
`OsdiTask::evaluate` calls and those reaching `api.eval` gave 15,498,864
prepared transient stamps and 15,402,400 model calls. No device had the
same voltage bits on every pin in two consecutive stamps.

The first prototype allowed eight lanes from 256 devices regardless of
CPU availability. Three alternating pairs on all 32 logical CPUs gave
36.48 → 26.62 s median wall and 62.13 → 66.46 s median CPU relative to
`cbc5735`. Two of the three pairs were slower. Restricting both builds
with `taskset -c 8-15` reversed the medians in another three pairs,
23.57 → 27.84 s wall and 43.28 → 53.97 s CPU.

To isolate the choice, repeat with the same dispatch and compile the
four-lane control with `-DMIRCH_OSDI_THREADS=4`. For the eight-lane
prototype use `Task::full_team` as the threshold on both CPU masks in
`CompactTeam::width`. Two pairs per mask gave these wall seconds.

| Allowed CPUs | Four lanes | Eight lanes |
|---|---:|---:|
| 8–15 | 15.82, 14.75 | 18.40, 20.54 |
| All 32 | 18.75, 23.25 | 14.65, 14.07 |

This led to keeping the four-lane cap on narrow masks. A final pair
against `cbc5735` on CPUs 8–15 took 15.50 → 14.86 s. Another on all
CPUs took 19.10 → 22.09 s. Peak reported child RSS was 21,248 KiB
throughout the study. Other jobs ran during the experiment. Affinity
alone cannot predict contention or guarantee a speedup.

### Distinguishing gate current from charge coupling

A static feedback path can require extra transient step limits to resolve
regeneration. In the pinned isothermal quasi-static model, DC gate current
flows through the tunneling terms controlled by IGCMOD and IGBMOD.
A gate resistor connects to the internal gate. It
cannot by itself complete a DC path to the channel. Read both selectors
after model setup and retain conservative feedback edges if either is
enabled or unknown. The integrator still includes all terminal charges,
and an actual loop through multiple stages still gets the feedback check.

On the ten-inverter topology from [plan.py](plan.py), using maxstep 0.5 ps,
rtol 10⁻⁵ and atol 10⁻⁷ reduced the accepted step count from 28,765 with
the previous feedback graph to 14,503 with the effective selectors. The
second inverter's first rising crossing moved by less than 6 × 10⁻²¹ s.
This measures a change in adaptive stepping. The serial and worker paths
with the same graph continue to agree exactly.

The [reference test](check.py) adds eight drivers to the original inverter
and checks the last stage after an edge crosses all nine stages. Against both
refined references, the largest observed differences for this synthetic
chain were 0.666 fs on the crossings, 5.01 µV on extrema and 0.000927 fC
on integrated supply current. All three solvers pass the same refinement
and accuracy tests as the original single stage.

## Host linker replay

On base `23a2f1d` with local pinning applied, we kept the eight Verilog-A
files and OpenVAF executable fixed and changed the linker from GNU ld to
gold (Binutils 2.42). Linker layout can change a file hash while preserving
the circuit measurements. To replay on a trusted Linux x86-64 host with
both linkers, start in a fresh checkout with
[local input snapshots](../../docs/models.md#supply-a-local-source-tree).

```sh
sources=../mirch-references
python3 tools/models.py --sources "$sources" -j2
alternate=$(mktemp -d)
ln -s "$(command -v ld.gold)" "$alternate/ld"
PATH="$alternate:$PATH" python3 tools/models.py --local-build --sources "$sources" -j2
python3 tools/models_check.py
```

The CMG 111 digest changed from `e4f510cc290b` to `b1afad86fe5b`
(prefixes shown). The installed and relocated examples matched the
original four crossings and both charge integrals exactly, including
the 220.877487 ps output rise. Reinstalling with gold and without
`--local-build` rejected the differing module. Editing a module and its
manifest together failed the executable's check. These observations
cover two linkers on one host. Changing LLVM itself could change
floating-point evaluation too.
