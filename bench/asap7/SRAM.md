# When does a read destroy the stored zero?

A faster write can cost the bit on read. In [this 6T column](sram.mi),
the word line connects two precharged bit lines to a cell storing zero
on Q. More access fins let the write driver discharge Q faster. During a
read those same devices inject more charge into Q and can turn on the
opposite pull-down. The decisive check is which state remains **after**
the word line turns off.

## Reproduce

Use the [all-corners ASAP7 kit](../../docs/pdk.md) and a solver built
with OSDI support. The runner checks the compiled module against the
pinned CMG 107 build before loading it. Keep the process files local.

```sh
out/mirch pdk init asap7 out/process/asap7-corners --all-corners --build-module --fetch
out/mirch pdk verify out/process/asap7-corners
python3 bench/asap7/sram.py
python3 bench/asap7/sram.py --full --json
python3 bench/asap7/sram.py --ngspice out/references/bin/ngspice-47
```

Use `--process DIR` and `--mirch PATH` for other locations. The default
check runs two standby biases, seven reads and four writes. A fresh
[ngspice comparison](sram_ref.py) is optional. The default uses stored
read voltages from the same recipe. JSON separates reference time from
the Mirch run including deck preparation, both solve and measurement
checks, worker startup and teardown. Any refusal, missing measurement,
unexpected bit, or reference discrepancy above 0.5 mV fails the run.

For a single case, copy the deck alongside the prepared library. The
second command below reproduces the destructive read with two instance
edits. Removing either edit protects the cell.

```sh
kit=out/process/asap7-corners
cp bench/asap7/sram.mi "$kit/"
out/mirch --osdi "$kit/process.osdi" run "$kit/sram.mi" --experiment read \
    access=3 skew=0V dut.n1.delvto=-45mV dut.p1.delvto=-45mV
out/mirch --osdi "$kit/process.osdi" run "$kit/sram.mi" --experiment write \
    access=3 kit.section=ss rail=630mV
out/mirch --osdi "$kit/process.osdi" run "$kit/sram.mi" --experiment standby \
    kit.section=tt rail=700mV skew=0V initial=700mV
```

## What changes the decision?

The 21 nm RVT cell shares two 80 Ω wires with three idle cells. Each
bit line has 12 fF. For reads the load splits equally between its two
ends. For writes it sits at the far end. Both experiments use a 5 ps
[prebias current ramp](../../tests/prebias/README.md) before the word
line rises at 15 ps. A 90 ps pulse begins falling at 105 ps. The final
samples at 165 ps test retention. All temperatures are 27 °C.

With one fin on each pull-up and pull-down and 90 ps pulses, increasing
the access fin count from one to three reduced the SS 630 mV write time
from 7.715 ps to 4.336 ps. Time runs from the rising word line's midpoint
to the complementary output's rising midpoint. At FF 770 mV the same
sizing change can reverse the sign of the bit-line differential.

| Access fins | Right inverter perturbation | Peak Q (mV) | Sense BR − BL (mV) | Stored Q |
|---:|---|---:|---:|---:|
| 1 | +45 mV gate offset | 177.32 | 228.46 | 0 |
| 3 | +45 mV gate offset | 770.00 | −64.11 | 1 |
| 1 | both thresholds −45 mV | 177.32 | 228.46 | 0 |
| 3 | neither | 305.75 | 311.53 | 0 |
| 3 | NMOS only −45 mV | 314.39 | 293.32 | 0 |
| 3 | PMOS only −45 mV | 306.43 | 309.74 | 0 |
| 3 | both thresholds −45 mV | 770.00 | −64.11 | 1 |

The table uses ngspice 47. The reference builds a separate electrical
deck from the same pinned model cards. It obtains all 12 signed clamp
currents in its own DC solve, imposes the initial voltages, then ramps
those currents to zero. It validates every initial voltage and the time
span, integrates using Gear with a 0.1 ps ceiling and compares peak Q,
sense at 105 ps and both final node voltages. Mirch used a 1 ps ceiling,
SDIRK2 and rtol 0.001. Maximum absolute disagreement was 47.25 µV.
Both tools use the same compiled compact model. This checks the
stimulus, initialization, integration and measurements. It cannot
independently validate the device equations. The gate-offset source
and the [signed threshold edit](../../docs/models.md) are different
experiments, even where these measurements agree closely.

### Does prebias cause the flip?

The optional ngspice replay also runs two different 340 ps cycles on
the FF column with both threshold edits. Each begins with Q high. It
writes a zero through the access transistors, recharges both bit lines
and disconnects the drivers with 10 Ω on, 1 TΩ off switches. There are
no imposed initial voltages or current ramps. At 179 ps, just before a
second word-line pulse, Q was below 0.6 µV in both cells and both bit
lines were within 1 µV of the rail. At 340 ps Q was 0.273 µV with one
access fin and 769.99955 mV with three. The destructive read survived
a change in the way the zero was written. This separate control checks
the bit decision, outside the matched 0.5 mV waveform comparison.

## Coverage and limits

- At TT 700 mV, swap the standby `initial` between 0 and 700 mV. With
  identical devices a symmetric operating point can satisfy DC KCL.
  The `nodeset` guesses select opposite equilibria, with the solved high
  and low nodes about 699.99975 mV and 0.24 µV. The initial hints are
  gone at convergence. A selected DC branch alone proves no stability.
- `--full` sweeps the +45 mV gate-offset cases over 1–2 pull-up fins,
  1–3 access fins, 1–4 pull-down fins and widths 90, 130, 180, 250 ps.
  Of 96 reads, four flipped, all with 1/3/1 fins. The other 92 retained
  a positive cell differential throughout and developed at least 75 mV
  of sense voltage. All 96 writes crossed and retained the new bit.
  The two standby checks and seven additional reads or writes give 201
  solves. Seven read cases have an independent numerical comparison.
- The workload follows a downstream sizing trial on `e989348`. Its
  original gate-offset grid failed twice on read and 30 times on write,
  covering 31 of the 96 designs. Replaying the original after the corner
  retry change (in `ffa3b26`) solved all 192 at unchanged tolerance. Against
  a tenfold tighter rtol, peak Q moved by at most 11.5 µV, sense by
  91.6 µV and write time by 13.5 fs. This public deck separately monitors
  all three idle cells and tests device edits and both standby states.
- These are short deterministic trials on a predictive process. The
  chosen shifts do not predict a statistical yield or an SRAM noise
  margin. Near a flip boundary, refine the step size, tolerance and
  physical stimulus before ranking designs.
