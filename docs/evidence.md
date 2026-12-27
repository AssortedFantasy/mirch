# Which answer would change the design?

These studies use different revisions, models and tolerances.
See [combined checks](integration.md) for their limits,
[timed comparisons](core-results.md) for speed and
[experiments](experiments.md) to measure a change.

## Timing and state

| Decision | What could change it? |
|---|---|
| [Assign a late NAND input](../examples/mi/sky130/README.md) | Process, temperature, slew and [receiver threshold](../bench/decision/threshold.md) can reverse the ranking. |
| [Widen a transistor](../bench/decision/README.md) | Before using a [delay gradient](../bench/gradients/README.md), check for a [glitch](../bench/session/which_transition.md) or [wrong window](../tests/mi_derived/README.md). |
| [Write one SRAM bit](../bench/sram/README.md) | [Coupling](../bench/disturb/README.md), [hidden state](../tests/mi_experiment/README.md) and [prebias](../tests/prebias/README.md) matter. A bit can flip and recover. Check [bound coverage](../tests/disturb/README.md). |
| [Sample a bus](../tests/logic/README.md) | The last bit to settle depends on [races](../bench/logic/README.md), [launch skew](../tests/skew/README.md), coupling and threshold. |
| [Size a routing switch](../bench/fpga/README.md) | A [shared configuration bit](../bench/pdk/SELECT.md) can droop and recover without flipping. |
| [Reorder ADC scans](../bench/adc/README.md) | Every fixed order can pass while switching orders exceeds half a conversion step. |

## Analog signals and interconnect

| Decision | What could change it? |
|---|---|
| [Hand off a reset circuit](../bench/handoff/README.md) | The receiving team may assume a different supply model. |
| [Check a package rail](../bench/power/README.md) | A frequency grid can miss a peak. A [wire fault](../bench/fault/wires.md) can lie between nodes. [DC tolerances](../bench/tolerance/README.md) may interact. |
| [Accept a matched link](ports.md) | A lossless cable can reflect 15% of the power between perfectly matched samples. |
| [Trust a small signal](../bench/noise/README.md) | [Cancellation](../bench/first_use/notch.md) and [feedback](../bench/analog/README.md) can magnify tiny errors. |
| [Reduce interconnect](../bench/extracted/README.md) | Load edits and [late echoes](../bench/line/README.md) can defeat structural assumptions. Check [AC cascades](../tests/ac/cascade.md) separately. |

## Models and scripts

| Decision | What could change it? |
|---|---|
| [Migrate an existing deck](../tools/import_spice/README.md) | [First-use trials](../bench/first_use/README.md) expose unsupported controls, devices and physical effects. |
| [Change process](pdk.md) | Wrappers and equation revisions matter even when every field parses. Try [ASAP7](../bench/asap7/README.md) or [academic cards](../bench/academic/README.md). |
| [Use a process card](../bench/pdk/README.md) | Check private nodes, temperature and bins in [connected circuits](../bench/pdk/CONNECTED.md). References can share [bulk](../models/bsim4/README.md) or [multigate](../models/osdi/README.md) equations. |
| [Compare MOS charge](../bench/charge/README.md) across analyses | Check current sign, [stored charge](../tests/bipolar/README.md), [omitted harmonics](../tests/rf/README.md) and startup equilibrium. |
| [Reuse a session](../bench/session/README.md) | [Replay](../bench/feed/README.md) a topology edit and undo. Compare results and [device identity](../tests/mi_device/README.md) with fresh processes. |

## What was actually accelerated?

Distinguish [whole scripts](../bench/cell/README.md) from [parallel device
work](../models/bsim4/workers.md), [factorization replays](../bench/linear/README.md)
and [RC checks](../bench/rc/README.md). A [synchronized bank](../tests/parser/README.md)
assumes identical behavior. Try [editing one copy](../tests/quotient/README.md).

The [converter](../lab/converter/README.md), [charge](../lab/charge/README.md),
[observability](../lab/observability/README.md) and [exact corner](../lab/corner/README.md)
trials establish results only for those lab experiments.
