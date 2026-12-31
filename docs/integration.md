# How far do the combined results travel?

The same simulator handles a checked project, an imported device library
and a stream of edits. The tests below ask where the apparent agreement
between two runs could still mislead a designer. They describe particular
revisions and inputs. Recheck the relevant rows after changing a model,
cache, solver or measurement.
For CPU and toolchain changes, [compare the same design on several platforms](platforms.md).
The [Yocto replay](../tests/yocto/README.md) groups 57 external reports
by circuit and explains which answers still need a different experiment.
The [Zepto checks](../tests/zepto/README.md) trace 83 further reports to
electrical controls, changed diagnostics and remaining limits.

## From an existing circuit to a working comparison

| Question | Evidence | Limits |
|---|---|---|
| Can I run a process I already use? | [Local sections and process adapters](pdk.md), [ASAP7 schematic and extracted cells](../examples/asap7/README.md), [SKY130 sizing](../bench/pdk/SKYFAMILY.md), [GF180MCU](../bench/gf180/README.md), [IHP](../bench/ihp/README.md) and [academic bulk models](pdk.md#academic-bulk-models) | Coverage is per device, equation revision and wrapper. No arbitrary vendor program execution. |
| Can I trust the corner change? | [Geometry edits and repeated setup](../bench/session/sizing.md), [supply and terminal bias](bias.md), [raw SKY130 AC](../tests/skyfamily/ac.py) | Even a 1 nm bin boundary can depend on unit conversion. The recorded card and the requested width are both relevant. |
| Can I reproduce a decision? | [Source records](stream.md), [resumable trials](../tools/study.md), [frequency sweeps](../bench/ac/README.md) | Frozen input deliberately ignores disk edits. An additional measurement can change the time grid or method. |
| Can fresh and reused answers both be wrong? | [High-side monitor](../tests/differential/README.md) and [comparison monitor](../bench/decision/README.md) | A large common voltage can hide a small difference. Additional samples far from the measurement do not refine it. |
| Will the DC answer survive startup? | [Thermal sharing and high-impedance sensing](../bench/verify/sharing.md), [magnetic startup](../bench/magnetics/README.md), [prebias](../tests/prebias/README.md) | Stability, load history and stored energy can change a verdict. Nominal equations omit manufacturing variation. |
| How would a design exploration script use Mirch? | [Routing circuits](../bench/fpga/README.md), [simultaneous switching](../bench/pdk/SELECT.md) and [stale wire loads](../examples/coffe/README.md) | The host constructs designs and ranks results. A fixed select voltage, unloaded wire or incomplete set of corners can reverse the choice. |
| Can I bring an existing SPICE script? | [Import diagnostics](../tools/import_spice/README.md) and [public examples](../examples/import_spice/replay.py) | Converting the deck does not execute its host language. Keep the loop and its decision policy in the caller. |

## When the circuits are connected

- A [100,356-unknown SRAM bank](../bench/asap7/BANK.md) has one destructive
  read. The three-column calculation predicts it under ideal supplies.
  A [finite shared rail](../bench/asap7/bank_guard.py) can reverse that
  decision. Check which other cells can change a shared terminal voltage.
- A [feedback stability sweep](../bench/stb/README.md) can miss a
  crossover between samples. Check the band and refine it before using
  a margin derivative. For [shooting PSS and PAC](shooting.md), repeat
  with a smaller step even if the period closes to tight tolerance.
- A [mixed-supply clamp](../bench/hetero/README.md) can deliver the same
  backfeed charge under different pad geometries and rail impedances.
  Record the rail excursion as well as the charge.
- The [432-transistor multiplier](../bench/pdk/MULTIPLIER.md) distinguishes a
  wrong product from a failed operating point. Check all inputs before
  comparing timing on the successful ones. The [DC counterexamples](../tests/differential/README.md)
  show how relaxing a limit can erase a real signal.
- The [SKY130 timing handoff](../bench/sta/README.md) exports a Liberty
  table and uses it in OpenSTA. A simultaneous transition can reverse
  the single-input pin ranking. Check the connected circuit again after
  editing the load.
- The [GF180 filter](../bench/gf180/FILTER.md) passes with three capacitor
  sizes at nominal passive values. Only one passes when the passives
  vary independently. This adapter covers a small-signal operating point.
- A good [frequency response](../bench/noise/stability.md) can conceal a
  growing disturbance. Read the stability status before interpreting a
  noise integral. A [second receiver](../bench/ports/calibration.md) can
  also expose a difference that no forward sweep could resolve.
- Compare [direct protection current](../tests/current/README.md) with
  supply current, [overload recovery](../examples/amplifier/README.md)
  with first band entry, or [compensation choices](comparison.md)
  before and after an extra measurement. In a [feedback loop](feedback.md),
  verify predictions against the measured history before accepting a command.

## Replaying process checks

The following checks answer different questions. In particular, two
engines can agree on an incorrect card translation when both read the
same converted file. The comparisons against raw inputs below help
isolate that risk.

| Check | Coverage | What is independent? |
|---|---|---|
| [Section selection](../tests/pdk/roundtrip.py) | 21 sections across SKY130, GF180MCU, SG13G2, ASAP7 and FreePDK45, including edits and undo | The same solver reads separate exports and the combined library. This checks selection, snapshot and binding behavior. |
| [Mixed libraries](../bench/verify/README.md#model-scope-in-a-mixed-library) | Use checked model imports with unused subcircuits, nested includes, local names and numbered families. Swap corners with a new seed. | Level 1 currents follow directly from the channel law. Separate BSIM4 cards check binding at a bin boundary. The GF180 and SKY130 controls use the same underlying equations. |
| [SKY130](../bench/pdk/SKYFAMILY.md) | Two 4,962-point DC runs, 50 AC cases and ten inverter runs | ngspice reads the raw wrappers. Model bin identities matched throughout both DC runs on `d4fcf94`. Maximum current differences were 0.574 and 4.84 fA. |
| [GF180MCU](../bench/gf180/README.md) and [academic bulk](../bench/academic/README.md) | 855 GF180 currents and 60 edges, plus 21 FreePDK45 and PTM pairs | Raw ngspice inputs and its circuit solver. The underlying BSIM4 evaluators are shared. |
| [SG13G2](../bench/ihp/README.md) | 144 current components and an inverter | Different host, wrappers and circuit integration. Both hosts load the same PSP module. |
| [ASAP7](../bench/asap7/README.md) and [standard cells](../examples/asap7/README.md) | 216 DC currents, 26 inverter cases and 24 schematic or extracted cell transients | ngspice shares the module. Xyce has its own compiled implementation. The reference cell decks retain the original pin order. |

## Public and independent checks

The [unfamiliar circuit suite](../bench/unfamiliar/README.md) contains
19 inputs including an amplifier, a regenerative comparator, a switched
capacitor sensor, a package rail and a mixed-model coupled fabric. At
`ddd5f11` 12 completed. At `febf3bd` all 19 met the suite's checks with
ngspice 47 Gear as the external comparison and a 480 s timeout. One
amplifier deliberately misses a crossing. Its correct response is an
incomplete measurement with a successful solve. The two large fabric
runs exceeded 120 s on that host. In a later run at `98cd093` all
19 still passed. The coupled and shielded fabrics completed in 59.73 s
and 73.86 s respectively. A further replay at `d4fcf94` after the
contact charge and section changes passed all 19. The coupled fabric
still missed the noise targets and the shielded one met them. The runs
took 63.17 s and 65.24 s. Machine load varied across these runs.

At `febf3bd` the [independent audit](../bench/verify/README.md)
passed four timed groups and twelve falsification groups with no skips.
A later high-impedance AC counterexample still found accurate-looking
answers with tiny linear residuals and the wrong terminal current.
The [sensor comparison](../bench/verify/sensor_compare.py) now tests a
well-conditioned formulation of the same circuit against the direct one.
The [generated DC tests](../tools/fuzz/README.md) use analytical load
lines and keep small reproducers. No set of generated cases closes the
space of future inputs.

## What stayed experimental

- The [device compiler](physics-ir.md) compiles expression plans for
  explicit laws. It does not compile arbitrary transistor libraries.
  Production-style BSIM and PSP examples use their own compiled evaluators.
- The [compact-model trials](../bench/compiler_jit/README.md) include
  failed voltage-based approximations, a reverse-loading counterexample
  and a comparison of kernel cost against script time. The default
  simulator retains full evaluations when an exact reuse rule fails.
- [Pulse reconstruction](../bench/analog/observe/README.md) compares
  sample interpolation with the stronger result available for certain
  polynomial inputs and linear circuits. A smooth fitted curve alone
  cannot certify that no hidden crossing occurred.
- [Connected designs](../bench/pdk/CONNECTED.md) include failed settings
  and a tight [latch experiment](../bench/pdk/HELDOUT.md). Do not infer a
  global speed ordering from the fastest passing row of a parameter grid.
