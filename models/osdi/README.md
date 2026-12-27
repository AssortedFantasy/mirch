# BSIM-CMG 111.2.1 via OSDI

For the predictive ASAP7 FinFET cards, use the
[BSIM-CMG 107.0.0 build and reference tests](../../bench/asap7/README.md).
The same solver accepts either version with its matching module.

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
as `./bsimcmg.osdi`. Neither the default executable nor the optional
executable without an explicit library runs a level 111 card.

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

## Connected switching chains

The [prepared transient plan](../../src/compact_team.hpp) evaluates CMG
devices into disjoint derivative ranges, then adds terminal currents and
charges in circuit order. All lanes use the same scalar evaluator. A hit
requires exact voltages on every private and external pin. No tangent
approximation enters a Newton residual. Failures return in device order.
Remapping a region can put a mutable handle in two lanes. That plan runs
serially. Worker selection mirrors [bulk MOS](../bsim4/workers.md) with
up to four lanes from 16 devices and up to eight from 512, subject to CPU
affinity. On [mixed decks](../mixed/README.md#worker-dispatch) with at
least 64 devices of each family, the eight-lane limit applies from 256
total. Slow dispatches trigger a temporary return to serial evaluation.
Build with
`-DMIRCH_OSDI_THREADS=1` to disable them.

[Plan checks](plan_test.cpp) alternate scalar stamps and worker evaluations
across a large gate step. A prototype updated G and C through the module's
permanent pointers while leaving the previous voltage and current cached.
At a repeated 0.8 V gate bias it returned 48.378 µA again but 18.7 pS of
transconductance in place of 309 µS. The check compares all I, Q, G and C
bits against scalar evaluation, including private nodes, alternating output
buffers, simultaneous failed devices, recovery and region reordering.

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
python3 models/osdi/plan.py out/mirch-osdi "$OSDI" --report
```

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
