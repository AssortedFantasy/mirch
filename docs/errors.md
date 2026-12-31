# What went wrong?

For a solver request, capture stdout with `--json`. Read the [exit code for
that command](interface.md#command-results) and keep the reply even on
failure. In a stream check each row before using its results.

| `solve` | `status` | What to do |
|---|---|---|
| `not_run` | `ok` | A check, inspection or plan completed without solving. |
| `not_run` | `invalid` | Read `error.code` and `error.message`. Fix the request or binding. |
| `failed` | `failed` | Check the failing analysis, point or time. A sweep can contain a solved prefix. |
| `ok` | `incomplete` | Examine individual measurement statuses. Other measurements may be usable. |
| `ok` | `ok` | Check the values against your requirements. Look for separate stability or decision fields. |

## Missing answers

For example, `out/mirch run examples/filter.mi --experiment charge dut.c=3nF --json`
exits 1. The circuit solves. The final voltage is about 0.811 V, so
`results.high.status` is `no_crossing_in_window`. Keep the original
deadline when deciding whether an extended run meets the requirement.

| Result status | First check |
|---|---|
| `no_crossing_in_window`, `not_settled` | Check direction, count, window and final level. A sampled trace can miss a short excursion. |
| `uncertain_crossing`, `ambiguous_crossing`, `uncertain_settling`, `uncertain_extremum` | Refine the grid around a contact, plateau or competing peaks. |
| `unresolved_jump` | Check both sides of a breakpoint and the [window boundaries](measure.md#interpreting-a-result). |
| `undetermined_dc`, `zero_conductance` | Check for a free DC voltage or an infinite incremental resistance. |
| `undefined_reference` | Check that AC probe terminals share a voltage reference. |
| `outside_sampled_band` | Inspect the actual last [frequency sample](measure.md#measure-a-frequency-response). |
| `undefined_db`, `undefined_phase`, `phase_wrap`, `ambiguous_phase` | Inspect complex components, zeros and phase steps near 180°. |
| `unresolved_fundamental` | Check the [Fourier window](measure.md#harmonics-and-distortion) and fundamental amplitude before interpreting THD. |

## Diagnostic codes

Search this page for the exact code. From a checkout,
`python3 tools/guide.py where E_SINGULAR` finds emitters and tests.
The message identifies the particular cause within a group.

### Request and binding

| Codes | First check |
|---|---|
| `E_OPTION`, `E_ARGUMENT`, `E_CASE` | Run `mirch COMMAND --help`. Check operands, conflicting output modes, case ID and path. |
| `E_IO`, `E_INCLUDE`, `E_LIBRARY` | Check file access, include base and selected library section. Stdin needs absolute paths. |
| `E_TOOL`, `E_HASH`, `E_SNAPSHOT` | Check installation, hashing support and identity of frozen inputs. |
| `E_DECK`, `E_SYNTAX`, `E_DIRECTIVE`, `E_UNSUPPORTED` | Inspect the first failing card. Check line one and [dialect](native.md#coming-from-spice-or-checked-input). |
| `E_NUMBER`, `E_SCALE`, `E_UNIT`, `E_RANGE` | Check dimension, prefix and allowed interval. Use `mirch --quantity 1nF` for checked input. |
| `E_NAME`, `E_DUPLICATE`, `E_FIELD`, `E_BIND` | Check spelling, repeated assignments and the scope of each name. |
| `E_PARAM`, `E_EXPR`, `E_STOCHASTIC` | Check dependencies, arithmetic domain and explicit `--seed` for a statistical draw. |
| `E_OVERRIDE` | Inspect the binding. Try `R1.r=2k` for a device or `load=2k` for a declared parameter. |
| `E_ANALYSIS`, `E_EXPERIMENT`, `E_COMPONENT` | Select one experiment and check the component signature and trajectory. |
| `E_SUBCKT`, `E_CONDITIONAL`, `E_PARALLEL` | Check [hierarchy](hierarchy.md), balanced delimiters, selected branch and shared nodes. |
| `E_NODE`, `E_NET`, `E_CONTROL` | Check node declarations and the controlling branch in its instance scope. |
| `E_DEVICE`, `E_MODEL`, `E_BIN`, `E_OSDI` | Check terminal order, geometry, model level, [build features and library path](models.md). |
| `E_BEHAVIOR`, `E_POLY`, `E_STORAGE` | Check expression support, affine terms and positive differential capacitance or inductance. |
| `E_WAVEFORM`, `E_SWITCH`, `E_THERMAL`, `E_COUPLING` | Check source knots, switching law, thermal connections or mutual inductance matrix. |
| `E_ASK`, `E_MEASURE`, `E_PROBE`, `E_WINDOW` | Check [probe syntax](measure.md), analysis, device support and saved interval. |
| `E_STITCH` | Check [SPEF connections](spef.md), instance paths and terminal names against the original net. |
| `E_STEP_PLAN`, `E_COMPARE`, `E_PDK`, `E_CHANNEL`, `E_SPEF` | Check the [host command](interface.md#host-commands) inputs and file format. |

### Solves and output

| Codes | First check |
|---|---|
| `E_IC`, `E_CONFLICT`, `E_SINGULAR` | Check imposed voltages, DC paths, ideal loops and [startup](transient.md). A singular equation alone does not identify a floating node. |
| `E_CONVERGENCE`, `E_NEWTON`, `E_BIAS` | Inspect the bias and worst equation. Read `error.dc` when present and compare residual and update tests. |
| `E_LINEAR`, `E_BACKWARD`, `E_RESIDUAL`, `E_NONFINITE` | Inspect scales, cancellation and the offending row. Keep the failing deck. |
| `E_STEP`, `E_STEPS`, `E_TIME_RESOLUTION` | Distinguish a rejected step, an exhausted step budget and time increments too small to advance. Check `--newton-log` on supported transients. |
| `E_GROWTH`, `E_UNRESOLVED` | Check growing modes or an unresolved event against independent dynamics before trusting the trajectory. |
| `E_FEED_CACHE`, `E_RACE`, `E_SENSITIVITY` | Inspect the specialized method, selected probes and [derivative coordinate](sensitivity.md). Compare an ordinary run with finite edits. |
| `E_SIZE`, `E_FP` | Check size limits and required floating-point environment. |
| `E_TRACE`, `E_RESULTS` | Check output path, file completion and result finiteness. |
| `E_INDEX`, `E_PATTERN`, `E_INTERNAL` | Preserve the request, solver version and smallest reproduction for [a report](../CONTRIBUTING.md#bring-a-circuit-problem). |

### Frequency, noise and periodic analyses

| Codes | First check |
|---|---|
| `E_AC_FREQ`, `E_AC_METRIC`, `E_AC_MODEL`, `E_AC_RANGE`, `E_AC_SIZE` | Check frequency grid, phasor projection, small-signal law and numeric limits. |
| `E_CASCADE`, `E_CASCADE_INDEX`, `E_LINE`, `E_LINE_POLE` | Check section indices, propagation delay, bias and proximity to resonance. |
| `E_PORT`, `E_PORT_DRIVE`, `E_PORT_RANGE` | Check [port pairs](ports.md), reference impedances and independent AC drives. |
| `E_TOUCHSTONE`, `E_TOUCHSTONE_PASSIVITY`, `E_TOUCHSTONE_RANGE` | Check file version, normalization, allowed gain and measured band. |
| `E_STB`, `E_STB_PROBE`, `E_STB_FREQ`, `E_STB_RATIO`, `E_STB_CROSSING` | Verify [probe placement](stability.md), return ratio and crossing resolution. |
| `E_NOISE`, `E_NOISE_BIAS`, `E_NOISE_MODEL`, `E_NOISE_UNSUPPORTED` | Check equilibrium, temperature and supported device noise laws. |
| `E_NOISE_INPUT`, `E_NOISE_SOURCE`, `E_NOISE_PROBE` | Verify the input source, noise contributors and AC magnitude probes. |
| `E_NOISE_FREQ`, `E_NOISE_RANGE`, `E_NOISE_LAG`, `E_NOISE_RESOLUTION` | Check frequency bounds, lag and integration resolution. |
| `E_HB_DRIVE`, `E_HB_MODE`, `E_HB_COLLISION` | Check drive frequencies, retained indices and coincident products. |
| `E_HB_ALIAS`, `E_HB_ORDER`, `E_HB_NEWTON` | Vary phase sampling, harmonic order and nonlinear tolerance independently. |
| `E_HB_DEVICE`, `E_HB_PORT`, `E_HB_RANGE`, `E_HB_SIZE` | Check supported devices, elimination accuracy and system size. |
| `E_PSS` | Inspect [warmup and closure](shooting.md), phase crossing and correction size. |

### Limits and faults

| Codes | First check |
|---|---|
| `E_WATCH`, `E_THRESHOLD`, `E_SAMPLE`, `E_FLOW`, `E_TAIL` | Check distinct watch nodes, distance from the initial threshold and disturbance solver diagnostics. |
| `E_SKEW`, `E_TOLERANCE`, `E_REFINE_SIZE` | Verify delay groups, independent resistance ranges and refinement size. |
| `E_FAULT_OPTION`, `E_FAULT_EDIT`, `E_FAULT_SELECTION`, `E_FAULT_WIRE` | Check fault type, selected resistors, endpoints and one voltage measurement. |
| `E_FAULT_DECK`, `E_FAULT_DEVICE`, `E_FAULT_SOURCE`, `E_FAULT_FLOAT` | Check the [linear fault network](../bench/fault/README.md), ideal sources and return paths. |
| `E_FAULT_FP`, `E_FAULT_CONDITION`, `E_FAULT_RANGE`, `E_FAULT_BOUND`, `E_FAULT_VERIFY` | Check arithmetic, conditioning and verification against a fresh edited circuit. Treat the fault ranking as unresolved. |
