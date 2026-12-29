# Which answer would change the design?

These studies use different revisions, models and tolerances.
See [combined checks](integration.md) for their limits,
[timed comparisons](core-results.md) for speed and
[experiments](experiments.md) to measure a change.

## When simulators disagree

Start with the direction of the current, the operating point and the
quantity being measured. Keep the original deck. Find a prediction that
neither executable supplied, then vary a condition that could break it.

| Question | Independent check | Change that matters |
|---|---|---|
| Which sign should the [switch response](../tests/switch/README.md#small-signal-sign) have? | Differentiate the conductance law, then perturb the DC control on each side. | Reverse the control span. The derivative must change sign. |
| Can an idle device be [noisy](../bench/noise/README.md)? | In classical thermal equilibrium a dissipative one-port has one-sided voltage PSD 4kT Re(Z). An isolated RC mode has voltage variance kT/C. | Change the resistance. The spectrum moves, while total variance stays fixed. Change a biased capacitor's differential capacitance and the variance changes too. |
| How fast can [a transformer discharge](../tests/bdf_quality/transformer.cir) a nonlinear capacitor? | Conserve flux in the shorted winding. Integrate v C(v) to get stored energy, then [integrate time along that orbit](../tests/bdf_quality/check.py). | Increase coupling toward unity. The first crossing speeds up even though the initial energy stays fixed. |
| Can [a buck converter](../bench/power/README.md#can-five-cycles-show-105-efficiency) appear more than 100% efficient? | Account for energy leaving the inductor and capacitor over the measurement interval. Include the gate drive. | Move or extend the window. Withhold the steady-state efficiency while stored energy drifts. |

Agreement can also mislead. Two hosts running the same compact model
can test the wiring, numerical method and measurements while sharing the
same error in a device equation. Two matching [AC responses](../bench/macromodel/README.md)
can even describe an unstable operating point. Check startup or perturb
the state before relying on a stationary result. A hardware claim needs
independent measurements with the fixture, bias, temperature and uncertainty
specified. Keep that claim open when only model results exist.

## When a solve starts working

These checks grew out of the SRAM handoff and the circuit campaigns by
Neon, Helium and Carbon. Start with the failure that would change a design.

| If the solver now… | Try to disprove the answer |
|---|---|
| Holds an SRAM bit indefinitely | [Nudge it both ways](../tests/bdf/README.md#compact-latch-hold) and predict growth from the small-signal circuit. Change the [gate and body connections](../models/bsim4/README.md#transients-with-simultaneous-gate-body-and-diffusion-contacts). |
| Completes a hysteresis loop | [Reverse and refine the grid](../tests/dc/README.md#following-a-fold). Check a cubic with known roots. |
| Returns a plausible rail voltage | [Sense the current](../tests/dc/README.md#small-voltage-drops-on-high-rails) and compare the contact drop with IR. Test all bits on [18 sensed supplies](../tests/linear/README.md#optional-asap7-adder-replay). |
| Gets through a converter in fewer steps | Close [load charge and winding volt-seconds](../tests/bdf/README.md#power-and-analog-checks). Vary [saturation](../tests/magnetics/README.md#deep-saturation). |
| Predicts a clamped reflection | Check [flight time and nonlinear termination current](../tests/line/README.md#bias-dependent-loads). Reflect it back into a mismatched driver. |
| Saves CPU in a sweep | Compare [one active chain with many replicas](../models/osdi/README.md#two-192-device-plans) at the same device count. Check the answers and time the whole job. |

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
| [Accept a matched link](ports.md) | A lossless cable can reflect 15% of the power between perfectly matched samples. A [receiver termination](../bench/ports/recover.md) can fix one deadline and break the next. |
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
