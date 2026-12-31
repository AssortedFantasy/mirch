# Partial writes and half-selected cells

Can a simulation skip most of an SRAM while catching the wrong bit flipping?
The [four-cell deck](../../examples/sram/write.cir) implements the
[SRAM experiment](../../docs/research/sram.md). Every cell has six MOSFETs,
two explicit storage capacitors and a shared wordline. The first read
disturbs the neighboring low node by **128.452 mV**. Narrowing its pull-down
from 4 µm to 0.6 µm raises the peak to **391.859 mV**. At 0.5 µm the first
read itself flips that neighbor.

Run from the checkout root. Only the last command needs
[ngspice and Xyce](../../docs/references.md). Omit `xyce` if you only
installed ngspice. Pass `--refs DIR` to use a different directory.

```sh
make
out/mirch --memory examples/sram/write.cir
python3 bench/sram/guard.py out/mirch
python3 bench/sram/check.py out/mirch --engines memory mirch --sweep --report out/writes.json
python3 bench/sram/check.py out/mirch --engines ngspice xyce \
  --sweep --step 0.5 --report out/write-refs.json
```

## What determines a write

The 1 V synthetic Level 1 cell uses explicit 2 fF storage and 20 fF bitline
loads. Dynamic currents flow through channels, including source reversal.
The additional rail switches use zero threshold, β = 10 mA/V² and a
zero-load controlled source on each gate. With rail R and bitline B, an
enabled gate sits at 1 V + (R+B)/2. The triode equation then gives
I = (B−R)/100 Ω throughout the nominal swing. Precharge and write use
1 ps command ramps. The switches follow the full MOS equation on those
ramps. External engines use tiny junction saturation current and gmin.
Leakage, body effect and intrinsic capacitance are outside this fixture.

After a 2 ns hold, read, write and read again. Precharge lasts 1 ns,
the wordline rises and falls over 10 ps after 100 ps setup, and the cell
resolves for 2 ns after release. Nominal 100 mV read delay from the
wordline midpoint is 61.223 ps. The [checker](check.py) distinguishes
failed write, wrong neighbor, destructive read and unresolved state using
both storage nodes of every cell at all three holds. Check peaks and signed
readback differential within 2 mV, crossing time within 2 ps and every
storage node within 0.1 V of the correct rail. Short write trials check
signed readback even when the requested bit was never written.

[Independent charge equations](reference.cpp) use the difference of two
squared overdrives, explicit elimination of coupled storage currents and
fixed RK4 steps. The reference shares no simulator implementation. Halving
0.125 ps to 0.0625 ps moved any observable by at most 0.005 of a budget.
Sweep the plateau from 0 to 200 ps at 10 ps spacing and refine each observed
transition to 1 ps. Each entry below gives the **last failed / first
successful** sampled plateau in ps. Only the selected Q access device changes.

| Q access width | Coupling per node | 0 → 1 | 1 → 0 |
|---|---|---|---|
| 2 µm | 0 | 29 / 30 | 29 / 30 |
| 2 µm | 0.2 fF | 32 / 33 | 32 / 33 |
| 1.5 µm | 0 | 32 / 33 | 40 / 41 |
| 1.5 µm | 0.2 fF | 34 / 35 | 43 / 44 |

On 250 trials, the largest fractions of a budget were 0.00557 for
`--memory` and 0.00127 for the general solver at 5 ps maximum step.
At that same cap ngspice 47 KLU produced four wrong write decisions and
Xyce 7.10 produced two. Both still missed the uncoupled 1.5 µm, 32 ps,
0 → 1 failed write at 1 ps. Both passed all cases at 0.5 ps, worst fractions
0.0302 and 0.0185 respectively. Set `--step 5` or `--step 1` above to replay.
Printed external measurements have finite resolution.

## Why the reduced equations agree

[The opt-in solver](../../src/sram.cpp) accepts given initial conditions,
grounded DC, PWL or pulse voltage sources, unloaded affine gate sources,
Level 1 channels with zero body effect and no intrinsic capacitors, positive
grounded storage capacitances and optional coupling trees. Only voltage
queries qualify. Other circuits fall through to the normal dispatcher.
Check `stats.method` to identify the actual path.

1. With diagonal capacitance, the voltage interval enclosing the initial
   state and all prescribed drain and source potentials is invariant.
   At its upper endpoint every incident channel can only remove charge.
   At its lower endpoint every channel can only add charge. A fixed gate
   strictly below turn-on throughout that interval allows removal of the
   channel. Coupling disables this rule. A time-independent component
   whose individual initial channel currents all vanish stays stationary.
2. Partition the rest by channel terminals, gate dependencies and capacitors.
   Components with identical initial states, coefficients, rail identities
   and pin numbering share one trajectory. A declaration reorder can reduce
   the number of matches. A parameter change splits a class.
3. A second pass keeps high-degree bitlines as shared dynamic variables.
   Given their trajectories, identical attached branches have the same
   solution. Sum the corresponding branch equations and multiply **all**
   their channel strengths and capacitances by the copy count. This
   preserves current and displacement charge at each bitline. Positive
   grounded C gives a nonsingular charge system with a unique trajectory.
4. Eliminate coupling trees from the leaves toward the root using positive
   series capacitances, then substitute back. Apply embedded Runge–Kutta
   3(2) steps to the remaining charge equations, ending steps at source
   corners. There is one common time grid. Point probes run only on the
   containing step. `device_evals` counts complete channel currents at
   derivative stages, including retries. It excludes preprocessing and
   overdrive-only tests, whose cost remains in elapsed time.

These structural equalities hold for the stated equations. The adaptive
error estimates are heuristic. Three failures motivated additional checks.

* [Grounded wordline](off.cir) has a −512 mV kick. Omitting the apparently
  off device predicts −667 mV at hold instead of −314 mV.
* [Crossing ramps](hidden.cir) give zero current at every stage of a single
  trial spanning the whole ramp. A cutoff check bounds charge on the
  straight line between endpoints and triggers refinement of the 23 mV peak.
* [Latch regeneration](../analog/latch.cir) starts with a 2 nV imbalance.
  Node-wise tolerances delayed the 100 mV crossing to 25.669 ns. Controlling
  differential curvature recovered 17.727527 ns, within 0.01 ps of the
  analytic crossing. At femtovolt imbalances even differential
  curvature control can lose growth. The [startup check](../../docs/history/transient.md#nonlinear-startup-check)
  compares accepted voltages against an independent projected drive in
  eligible small circuits. It can report `E_GROWTH` even on a run that
  requests only an endpoint. The guard suite also changes a quiet load
  and checks six batch edits across a write boundary.

## Alternating writes

[The scaling driver](scale.py) generates fresh, fully enumerated transistor
decks. All writes invert the selected bit. `--rotate N` cycles through N
rows, `--dense` writes the whole addressed row, and `--coupling .2` adds
0.2 fF per node. Representative columns cover the selected column and both
parities of identical neighbors. Without coupling, every unaddressed row
is stationary. With coupling, an external reference must keep the same
row count. The command below checks all final storage nodes plus the
representatives at earlier holds.

```sh
python3 bench/sram/scale.py "$refs/Xyce-7.10.0" --engine xyce --rows 2 --columns 3 \
  --writes 64 --step 2 --report out/sram-gold.json
python3 bench/sram/scale.py out/mirch --rows 256 --columns 256 --writes 64 \
  --audit --activity --gold out/sram-gold.json --report out/sram-bank.json
python3 bench/sram/scale.py out/mirch --rows 16 --columns 16 --writes 8 \
  --rotate 4 --dense --audit --activity --report out/sram-dense.json
```

### Measured script times

Each measurement launches a fresh Python worker, generates the full deck,
executes one simulator, consumes its output, checks rails and compares peaks.
The clock ends after consuming the worker's JSON. Hashing the input is
included. Preparing the reference and hashing binaries are outside the clock.
The 16 × 16 runs below used 64 alternating writes to one cell, 512 rail checks,
128 peak measurements, `rtol=1e-4`, 10 ps maximum step and a 2 ps Xyce
reference on two rows and three columns. All three runs per engine passed.
Use the preceding commands with `--rows 16 --columns 16` and omit
`--activity --audit`. For a reference engine, substitute its binary and add
`--engine ngspice` or `--engine xyce`.

| Engine | Median script s | Range s | Max child peak KiB |
|---|---:|---:|---:|
| Mirch `--memory` | 0.1125 | 0.1111–0.1929 | 20,224 |
| ngspice 47 KLU | 15.18 | 14.84–18.76 | 20,224 |
| Xyce 7.10 | 28.25 | 26.39–29.58 | 71,424 |

These are fixed-setting measurements on a shared CPU with normal filesystem
caching. The child RSS high-water mark can include process-launch overhead.
This experiment did not search the best tolerances for each program.

On a **256 × 256** deck, 132,626 unknowns reduced to 12 evolving voltages.
One run took 1.21 s and 263,616 KiB. At 2 ps the same 64-write run took
1.11 s and peak values agreed within 1 pV. Checking every final storage
node plus per-access activity took 2.25 s. After the first access, 0.390625%
of storage and bitline nodes swung at least 0.1 V per access. Complete
channel evaluations numbered 10,203,596 across 105,535 accepted steps and
25,280 retries, 0.006604% of evaluating every transistor at every stage.
Both full-size external engines timed out at 60 s per simulation with a
10 GiB address-space cap. A same-size speed ratio remains unmeasured.

Adding 0.2 fF coupling across the bank raised the reduced state count to 24
and took 1.27 s. Before combining equivalent branches on shared bitlines,
the same 64 writes required 1,542 states and took 12.15 s. The largest
difference in measured peaks was below 4 pV. An independent two-write
check retaining all 256 rows and three columns gave a second-access
quiet-node peak of 36.184 mV in Mirch, 36.194 mV in ngspice and 36.200 mV
in Xyce at a 0.5 ps external step cap. Removing the extra rows from the
reference here would change the bitline load.

Remaining costs include parsing 20.5 MB of explicit text for the uncoupled
bank, storing the full input and revisiting every active class on the
global grid. Process-model leakage, distributed wiring, arbitrary mismatch
and variations in shared rails require separate evidence.
