# Can the multiplier start at every word?

Predict the answer with integer multiplication. Then ask the electrical
questions. Will every output start at the right rail? How late does the
last bit settle after a carry propagates? If two choices of time grid
agree on that delay, will they agree on the charge taken from the rail?

[The driver](multiplier.py) builds an unsigned 4×4 column compressor using
the public [ASAP7 RVT schematic library](../../examples/asap7/README.md).
Sixteen AND2x2 cells form the partial products. Each of twelve FAx1 cells
takes the next three signals in one column, with ground for a missing
third input. A pair of INVx1 cells restores the complemented sum and carry.
Append the sum to that column and the carry to the next. The resulting
52 cells contain 432 CMG 107 transistors. Use TT at 25 °C, 700 mV,
ideal drivers and 2 fF per product bit. There are no extracted wires.

## Replay

Prepare a model-enabled binary and the single-corner TT design with
`process.osdi` and the positional RVT library as in the
[cell example](../../examples/asap7/README.md). Run its process and cell
verification commands before measuring. Use trusted model modules only.
Continue from the project root in that shell.

```sh
export MIRCH="$solver" ASAP7="$design"
run=$(mktemp -d)
python3 bench/pdk/multiplier.py dc --jobs 4 --report "$run/dc.jsonl"
python3 bench/pdk/multiplier.py tran --b 15 --report "$run/many.jsonl"
python3 bench/pdk/multiplier.py tran --b 9 --report "$run/carry.jsonl"
tail -1 "$run/dc.jsonl"
tail -1 "$run/many.jsonl"
```

Each case starts a new process. A failing case remains in the report.
The script exits nonzero for any failure or excessive grid difference.
For a quick replay, isolate one DC word or one transient control. The
single-control run checks logic and measurements only.

```sh
python3 bench/pdk/multiplier.py dc --a 7 --b 9 --report "$run/one.jsonl"
python3 bench/pdk/multiplier.py tran --width 2 --controls trial \
    --emit "$run/decks" --report "$run/small.jsonl"
"$MIRCH" --osdi "$ASAP7/process.osdi" "$run/decks/u2-1-3-trial.cir"
```

Reports and emitted decks require new filenames. Keep them outside Git.
Use `--width 3` for an intermediate topology. Use `--timeout` to change
the 600 s limit per child process. On builds with selectable integration,
`--method bdf`, `--method trap` or `--method sdirk2` requests that method in each transient
deck and checks it in the returned statistics. Omit it to test the build
default, including on older executables.

Use `--width 8` to drive 64 ANDs and 56 full adders with 112 inverters
(1,952 transistors). The default transition becomes 127 × 255 → 128 × 255,
so all 16 product pins must represent 32,385 before launch and 32,640
at the end. A full DC census at this width runs 65,536 cold starts.
To check one word and then the powered carry path, run

```sh
python3 bench/pdk/multiplier.py dc --width 8 --a 127 --b 255 --report "$run/dc8.jsonl"
python3 bench/pdk/multiplier.py tran --width 8 --power-up --controls trial \
    --ngspice "$NGSPICE" --cache "$work/models" --report "$run/ramp8.jsonl"
```

## A large cold start

Above eight bits, specify both operands for one DC case. A 16-bit
census would need over four billion processes. Use up to 32 bits to
exercise the [cold initializer](../../tests/dc/channel-seed.md). There
are 1,024 ANDs, 992 full adders and 1,984 inverters at that width,
for 33,920 transistors. The transient driver retains its smaller
widths and 800 ps measurement window.

```sh
MIRCH_THREADS=1 python3 bench/pdk/multiplier.py dc --width 32 \
    --a 1431655765 --b 4294967295 --report "$run/wide.jsonl"
```

The integer answer is `0x55555554aaaaaaab`. At `92a4a83` the generated
152,770-unknown system took 16 Newton iterations. All 64 pin voltages
were within 0.2 µV of their predicted rails. One x86-64 run took 6.89 s
of wall time and used 217 MiB peak child RSS. Two other DC words,
305419896 × 2596069104 and 0 × 0, took 20 and 19 iterations. These
three starts leave almost the entire input space untested and make
no claim about switching delay.

For an [all-corners project](../../examples/asap7/README.md#check-logic-and-global-supplies-across-corners)
use `--section tt`, `ff` or `ss`. Set `--temp` in °C. If the native CMG
module lives outside the project, supply its trusted path with `--osdi`.
The report records its digest instead of requiring a match to the
original machine's binary. The paired ngspice experiment still uses
the single-corner project at 25 °C.

```sh
MIRCH_THREADS=1 python3 bench/pdk/multiplier.py dc --width 32 \
    --asap7 "$across" --section ff --temp -40 --osdi "$ASAP7_OSDI" \
    --a 4294967295 --b 4294967295 --report "$run/ff-cold.jsonl"
```

A separate driver using the same generator on `655c040` tried three
operand pairs at TT/27 °C, FF/−40 °C and SS/125 °C. In hexadecimal the
pairs were 55555555 × ffffffff, ffffffff × ffffffff and 87ab4923 × 58bdd6f1.
All nine cold starts on each of the [five Linux builds](../../docs/platforms.md)
matched integer multiplication. The largest rail deviation was 10.5 µV.

## Supply lead

`--bondwire` feeds every cell through one series 0.1 Ω resistor and
100 pH winding from Vdd. The control sources still have ideal drives.
Both simulators receive the same RL section. This is a sensitivity
experiment with illustrative values, without an extracted package model.

```sh
python3 bench/pdk/multiplier.py tran --bondwire --method bdf --controls trial fine \
    --report "$run/lead.jsonl"
python3 bench/pdk/multiplier.py tran --bondwire --method bdf --controls trial \
    --power-up --ngspice "$NGSPICE" --cache "$work/models" --report "$run/ramp-lead.jsonl"
```

The 4×4 TT launch produced 105 → 120. From base `47fcc29` the
[adaptive order controller](../../docs/history/bdf.md#inductors-and-trapezoidal-integration)
reduced equilibrium-start trial steps from 92,732 to 18,307. Fine took
24,632. Both reached order five with three temporary reductions.
Trial and fine differed by at most 0.0021 fs on bit times and 0.0022 aC
on charge. This is a grid-sensitivity check on the same model.

On power-up, trial reached the last band at 711.863 ps and drew
42.61984 fC over the measurement window. Against the 0.25 ps Gear grid,
maximum differences were 2.80 fs for bit times, 2.28 µV for extrema,
0.313 µV for samples and 0.183 aC for signed charge. Halving Gear's own
grid moved the last bit time by 9.13 fs. On one logical CPU under
concurrent load, trial took 60.4 s (38,707 steps) versus 23.8 s for fine
Gear. The three launches together took 95.1 s and the largest child
used 25 MiB. These observations do not demonstrate a speed advantage.

On the [BSIM4 chain with an RL lead](../../docs/history/bdf.md#replaying-the-decision),
raising only `maxsteps` to 200,000 allowed BDF to complete in 56,325
steps versus 4,454 for SDIRK2. A diagnostic run with the winding guard
disabled still took 20,861 steps. The feedback checks can see return
paths through a supply that is no longer held at a prescribed voltage.

## Read the result

* DC covers all 256 ordered input pairs. Checks require eight finite
  voltages, each within 70 mV of its predicted rail. A bit in the
  opposite rail band gives `wrong`. Other misses give `out_of_band`.
  A failed solve retains its error code, separate from both verdicts.
* Transients start at A = 7 and ramp to 8 over 50–70 ps with B fixed.
  Check the products at 40 and 800 ps. With B = 15 expect 105 → 120.
  With B = 9 expect 63 → 72. Use `--a`, `--after` and `--b` to change
  the launch. Measure the latest entry into each final logic band
  (high ≥ 630 mV or low ≤ 70 mV) through 800 ps, starting at 50 ps.
  The reported `ready_s` is the latest of these eight absolute times.
  A bit that ends where it started can leave the band and return.
  This is a sampled estimate and can miss intersample excursions.
* Also record min and max on each output and signed Vdd charge from
  50 to 800 ps. The current reference points **into** the source.
  Multiply by −0.7 V for energy delivered. Compare all bit times,
  both extrema, each sampled voltage at 40, 250, 400 and 800 ps,
  and the charge against the last requested profile in the table below.
  Missing comparisons stay absent if the reference fails. Screen with
  the [ASAP7 cell budgets](../../examples/asap7/README.md) of 100 fs,
  0.5 mV and 5 aC. These are sensitivity checks on this grid family.
  The same engine can share a timing or charge error at every resolution.

| Profile | Maximum step | Relative tolerance | Absolute tolerance (V) |
| --- | --- | --- | --- |
| loose (opt in) | 5 ps | 10⁻³ | 10⁻⁵ |
| trial | 2 ps | 10⁻⁴ | 10⁻⁶ |
| fine | 1 ps | 5 × 10⁻⁵ | 10⁻⁷ |
| default | automatic | 10⁻⁵ | 10⁻⁸ |

The first JSON line records the request count, executable, model and cell
hashes, allowed CPUs and load. Each `case` includes the deck hash, full
reply in SI units and wall seconds from generation through consumption.
Read `case.reply.stats` for the method, unknowns, accepted steps,
rejections, Newton iterations, linear solves, factorizations and
factor columns. Timed-out processes can have no reply. The final
`summary` gives case counts, differences, total simulator CPU seconds,
largest child peak RSS (KiB on Linux) and campaign wall seconds including
setup and row writes. Per-case CPU seconds apply only to sequential runs.
The child RSS includes the launcher's footprint at fork. When a shell
runs the driver with `exec` after reaping other children, their CPU cost
is subtracted from the total. If their peak memory could mask this run,
`peak_may_be_inherited` marks the reported maximum as an upper bound.

## Differentiate initialization from integration

An equilibrium solve and a brief power-up can both produce 105 at
the initial pins. They can leave different voltages inside the stacks.
Use a second experiment to give two integrators the **same named
waveforms**, including the supply. With ngspice 47, KLU and the raw TT
cache from the setup above, run

```sh
python3 bench/pdk/multiplier.py tran --b 15 --power-up --controls trial \
    --ngspice "$NGSPICE" --cache "$work/models" --report "$run/ramp.jsonl"
```

All sources start at zero. Vdd and the initial inputs ramp together
over 0–50 ps. Wait 500 ps. Launch at 550 ps and stop at 1,300 ps.
The other observations shift by the same 500 ps. The report still gives
absolute times. Subtract 500 ps to compare against the original time axis.
Omit `--ngspice` for Mirch alone. The `--emit` option writes Mirch
decks only.

[The reference driver](multiplier_gear.py) reads the pinned TT model
source, loads the same CMG module, and runs second-order Gear with
step caps of 0.5 and 0.25 ps. Relative tolerances are 10⁻⁵ and 10⁻⁶.
It rejects warnings and incomplete traces. It independently interpolates
the last band entry, samples and clipped trapezoidal integral from
the recorded output voltages and supply current. The comparison uses
the finer ngspice grid as reference, including a check of ngspice's
own refinement. The shared CMG implementation and cell conversion leave
common model errors untested.

## Observations

On `cbc5735` the DC sweep gave 27 correct words and 229
`E_CONVERGENCE` failures. Zero completed words were wrong. After
[the DC update change](../../tests/differential/README.md), all 256
completed with a worst rail error of 0.200 µV. Reversing the order of
instance and load declarations also passed all 256. So did replacing
all three FIFO removals by `col.pop()`, which changes the compressor
wiring. Those controls address DC only.

For a transient sensitivity check, restrict the benchmark to one
available logical CPU on Linux. Include the loose profile to reproduce
a charge-budget failure. This command is expected to exit nonzero on
the baseline.

```sh
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
taskset -c "$cpu" python3 bench/pdk/multiplier.py tran --b 15 \
    --controls loose trial fine default --report "$run/grids.jsonl"
```

The table uses `cbc5735`, executable SHA-256 beginning `0c96a498cb57`
and CMG `8dd6b3fa5ea0`. The last two columns compare each profile to
defaults. Wall seconds include generating and consuming each case.
The host was shared. A separate run with automatic worker selection
took 286 s at defaults with the same 54,678 steps. Wall time is sensitive
to contention and available workers.

| B = 15 | Wall s | CPU s | Steps | Rejected | Newton | Solves | Factors | Worst bit Δ fs | Charge Δ aC |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| loose | 16.49 | 16.46 | 2,134 | 110 | 11,234 | 11,600 | 4,538 | 1.283 | **15.610** |
| trial | 51.84 | 51.76 | 8,178 | 120 | 36,241 | 37,266 | 11,398 | 0.106 | 3.449 |
| fine | 115.85 | 113.31 | 18,076 | 224 | 78,098 | 80,796 | 23,278 | 0.025 | 1.226 |
| default | 329.93 | 321.15 | 54,678 | 342 | 229,981 | 247,081 | 64,958 | — | — |

The four cases took 514 s in all. Peak child RSS was 21 MiB.
Bit 6 settled last at 212.232077 ps with −42.720234 fC signed charge
at defaults. The loose result changed the word time by just 0.611 fs
while exceeding the charge budget threefold. B = 9 originally failed
at startup. On the DC fix candidate (`4a24d0c6faa6`), bit 4 settled
last at 129.866027 ps and charge was −13.974088 fC at defaults.
The loose grid again passed timing but missed charge by 7.799 aC.

With the prescribed power-up, Mirch trial gave bit 6 at **712.026904 ps**.
The refined ngspice trace gave **712.029959 ps**. Maximum differences
over all eight bits were 3.33 fs for band entry, 2.72 µV for extrema
and 0.39 µV for sampled voltages. Charge differed by 4.122 aC.
Ngspice refinement alone moved the last bit 8.75 fs and charge 0.067 aC.
Subtracting the 500 ps offset, the powered-up Mirch bit arrived 205 fs
earlier than its trial result from equilibrium. Simply trusting the
correct prelaunch word would hide a difference larger than the entire
100 fs budget. This check gives no independent timing reference for the
equilibrium experiment.

### Same host, same controls, integrated solver

With the 432 devices connected, all 256 DC starts passed on `d381c6c`.
The same census failed on 229 inputs at `cbc5735`. For the 105 → 120
transition we ran both executables against identical decks and the same
CMG module on eight allowed logical CPUs. Use the commands above with
`taskset -c` and an available CPU list, `--controls trial` or
`--controls default` and a new report per run. The solver selected
SDIRK2 in each case. Trial shows medians of three pairs in AB, BA, AB
order. Default is one BA pair. Both binaries used automatic worker
selection inside the same mask.

| Build | Control | Wall s | CPU s | Steps | Rejected | Newton | Solves | Factors |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cbc5735 | trial | 13.50 | 38.85 | 8,178 | 120 | 36,241 | 37,266 | 11,398 |
| d381c6c | trial | 9.75 | 32.37 | 7,369 | 103 | 33,185 | 36,756 | 10,821 |
| cbc5735 | default | 87.20 | 249.83 | 54,678 | 342 | 229,981 | 247,081 | 64,958 |
| d381c6c | default | 59.81 | 198.37 | 47,935 | 240 | 203,099 | 264,745 | 58,613 |

At defaults the new solve took **more** linear solves despite fewer
Newton iterations and factorizations. The maximum changes across builds
were 0.0028 fs on individual bit times, 5.6 nV on sampled voltages and
0.025 aC on rail charge. The new trial result differed from its own
default by up to 0.120 fs and 3.633 aC. Peak child RSS stayed at or
below 24 MiB. The shared host affects timing. Executable hashes begin
`0c96a498cb57` and `bd0cadab1af4`, respectively.

Power-up on `d381c6c` needed 9,121 trial and 19,240 fine steps.
Against the finer ngspice run with that same ramp, the worst bit times
differed by 3.29 and 3.34 fs and charge by 4.361 and 2.008 aC. Both
engines used the same compact model. The equilibrium comparison above
still compares two versions of Mirch.

## A smaller power-up stall

On `cbc5735` a separate 4×4 powered-up run at `fine` timed out after
400 s. With `maxsteps=3000` and a full trace, trial reached 567 ps but
fine reached just 3.31 × 10⁻²⁰ s. The discrepancy is already visible
on one loaded inverter. This deliberately limited experiment should
stop with `E_STEPS`. Compare the **time reached** in that diagnostic.

```sh
"$MIRCH" --osdi "$ASAP7/process.osdi" - <<EOF
.include "$ASAP7/process.inc"
.include "$ASAP7/rvt/schematic/INVx1_ASAP7_75t_R.inc"
Vdd vdd 0 pwl(0 0 50p .7)
.temp 25
Va a 0 pwl(0 0 50p .7)
Xg a vdd 0 y INVx1_ASAP7_75t_R
Cload y 0 2f
.measure out v(y) at=50p
.tran to=50p maxsteps=100 maxstep=1p rtol=5e-5 atol=1e-7
.end
EOF
```

Use an absolute `ASAP7` directory for stdin. The original run reached
1.55 × 10⁻²¹ s. Remove Va and change the Xg input from `a` to `vdd`.
Both pins still see the same prescribed ramp, and the output should
be unchanged. This version reached 18.82 ps. Tying the pins changes
the source currents, so compare only the voltages. Keeping the separate
sources and removing the load reached 18.18 ps. A passing isolated
inverter with no load would have missed the stall.

### Regression after the charge retry

The [short check](inverter_start.py) raises the step limit to 2,000.
Both source arrangements must finish at trial and fine settings.
Compare a 1 ps grid of output voltages and the peak to within 1 µV,
about 0.01% of the peak. The first command compares against fine with
tied pins. The second also checks ngspice Gear with 0.025 and 0.0125 ps
step caps and uses the finer trace as reference.

```sh
python3 bench/pdk/inverter_start.py
python3 bench/pdk/inverter_start.py --ngspice "$NGSPICE" \
    --cache "$work/models" --report "$run/inverter.json"
```

On the baseline the separate-source fine run stalled at 4.54 × 10⁻²⁰ s
after 2,000 steps. With the charge-difference retry (executable SHA-256
beginning `68651d341943`), the fine runs finished in 418 steps with
separate sources and 411 tied. At 50 ps the outputs agreed within
0.113 nV. Across all four runs the worst difference against refined
ngspice was 0.273 µV. Ngspice refinement changed the results by at most
0.023 µV. The refined peak was 10.377573 mV.

The earlier retry candidate (`e8b1aee8e231`) also completed the full
4×4 power-up case at trial and fine in 9,118 and 19,245 steps.
Against the same 0.25 ps ngspice grid the last bit differed by 3.06
and 3.10 fs, charge by 4.37 and 2.01 aC. Replay with
`--power-up --controls trial fine` and the ngspice options above.

## Reuse the independent power-up measurements

The [workflow scoreboard](../../tools/testing.md#can-a-whole-design-question-be-answered)
checks both widths against the [saved reference](multiplier-gear.json)
from the Gear replay above. The reference includes the TT module and
input hashes, ngspice 47 binary and deck hashes, the finer trace's
measurements and the absolute change from the coarser trace. To regenerate
the observations, run the `--power-up --ngspice` commands for each width,
then inspect `case.ngspice` on `ng_fine` and the `ng` entry of
`summary.absolute_differences`. Use the same pinned TT process and cells.
The decks and compact-model implementation remain shared.

On four allowed logical CPUs with other work running, we replayed both
widths at `trial` using `e989348` (SDIRK2, SHA-256 prefix `fa3c015f`) and
the BDF candidate (`b41a1f88`). Wall seconds include generating each deck,
starting the executable and consuming results. BDF gives two observations
of that same case. Peak child RSS was at most 51 MiB across these runs.

| Width | Method | Wall s | Steps | Worst bit error fs | Charge error aC |
|---|---|---:|---:|---:|---:|
| 4 | SDIRK2 | 24.85 | 9,121 | 3.29 | 4.359 |
| 4 | BDF | 4.38, 2.71 | 2,451 | 3.30 | 0.107 |
| 8 | SDIRK2 | 339.18 | 22,725 | 3.41 | **16.814** |
| 8 | BDF | 40.40, 34.05 | 4,674 | 3.41 | 0.212 |

All four calculated the correct words. The 8-bit SDIRK2 case exceeded the
unchanged 5 aC charge budget. Gear's own 8-bit refinement moved charge by
1.83 aC and the sample on bit 11 at 750 ps by 0.400 mV against a 0.5 mV
budget. The BDF discrepancy on charge is smaller than this reference
movement. These individual runs establish neither a speed ratio nor a
repeatable three-second deadline.
