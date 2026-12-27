# Which answer would change the design?

These experiments use different revisions, models and tolerances. See the
[combined results and unresolved cases](integration.md) for the scope
of the current comparisons. Use the
[common solver comparisons](core-results.md) for timed scripts and the
[experiment guide](experiments.md) for a new comparison.

| Question | Try it | What could invalidate the conclusion? |
|---|---|---|
| Can a colleague reproduce the fix? | [Board reset handoff](../bench/handoff/README.md) | The receiving team may assume a different supply model. |
| Which pin should get a late signal? | [NAND input timing](../examples/mi/sky130/README.md) and [all receiver thresholds](../bench/decision/threshold.md) | The winner can reverse with process, temperature or input slew. |
| Should I widen a transistor? | [Compare widths](../bench/decision/README.md) and [differentiate delay](../bench/gradients/README.md) | [A fresh glitch](../bench/session/which_transition.md) or [wrong integration window](../tests/mi_derived/README.md) changes the winner. |
| Does a register keep its bit? | [SRAM writes](../bench/sram/README.md), [coupled disturbance](../bench/disturb/README.md), [hidden state](../tests/mi_experiment/README.md), [latch prebias](../tests/prebias/README.md) | [Disturbance bounds](../tests/disturb/README.md) only cover supported devices. A bit can flip and recover. |
| When can the entire bus be sampled? | [Multiplier apertures](../tests/logic/README.md), [adder races](../bench/logic/README.md), [skew](../tests/skew/README.md) | The last settling bit can depend on launch timing, coupling and the receiver threshold. |
| Will the rail stay within tolerance? | [Package antiresonance](../bench/power/README.md), [DC tolerances](../bench/tolerance/README.md), [wire faults](../bench/fault/wires.md) | A frequency grid can skip the peak. A fault site can lie between nodes. Separate uncertainty checks need not compose. |
| Is the link matched? | [Port waves and Touchstone export](ports.md) | A lossless cable can look perfectly matched at every measured frequency and reflect 15% of the power in between. |
| Can I trust a small signal? | [Noise](../bench/noise/README.md), [hidden notch](../bench/first_use/notch.md), [regenerative feedback](../bench/analog/README.md) | Cancellation and positive feedback can magnify tiny signal errors. |
| May firmware reorder ADC scans? | [Balanced frames](../bench/adc/README.md) | Every fixed order can pass while changing the order between frames exceeds half a conversion step. |
| Can an existing design cross a process boundary? | [Process adapters and model sections](pdk.md), [ASAP7](../bench/asap7/README.md), [academic cards](../bench/academic/README.md) | A particular equation revision or a wrapper can change the result even if every field parses. |
| Does the larger switch still win when the whole bus moves? | [External host study](../bench/fpga/README.md), [shared configuration bit](../bench/pdk/SELECT.md) | A stored high bit can droop and recover without flipping. |
| Can I use a real process card? | [SKY130](../bench/pdk/README.md), [connected circuits](../bench/pdk/CONNECTED.md), [bulk](../models/bsim4/README.md), [multigate](../models/osdi/README.md) | Model revision, private nodes, temperature, binning and shared reference equations matter. |
| Is charge consistent across analyses? | [MOS charge](../bench/charge/README.md), [bipolar storage](../tests/bipolar/README.md), [mixer harmonics](../tests/rf/README.md) | Check current sign, stored charge, omitted harmonics and startup equilibrium. |
| How much interconnect can I keep? | [Extracted arrays](../bench/extracted/README.md), [echoes](../bench/line/README.md), [AC cascades](../tests/ac/cascade.md) | An edited load or off-period reflection can destroy a structural identity. |
| What survives a second run? | [Live and frozen edits](../bench/session/README.md), [replay](../bench/feed/README.md), [device identity](../tests/mi_device/README.md) | Compare a changed topology and return to baseline against independent fresh processes. |
| What happens outside the examples? | [First-use trials](../bench/first_use/README.md) and [migration planning](../tools/import_spice/README.md) | Unsupported controls, devices or physical effects require a deliberate rewrite or another model. |

## What was actually accelerated?

Separate [parallel device work](../models/bsim4/workers.md) and [whole scripts](../bench/cell/README.md) from [factorization
replays](../bench/linear/README.md) and [RC reference checks](../bench/rc/README.md).
A [synchronized bank](../tests/parser/README.md) represents repeated
identical behavior. An [uncompressed edit](../tests/quotient/README.md)
tests what happens when a copy changes.

The [closed-loop converter](../lab/converter/README.md), [charge
experiments](../lab/charge/README.md), [observability trials](../lab/observability/README.md)
and [exact corner reference](../lab/corner/README.md) live in the lab.
A result there only covers the corresponding experiment.
