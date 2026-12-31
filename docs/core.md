# Working on the simulator

Run `out/mirch run examples/filter.mi --experiment charge --explain`.
With the [filter](../examples/filter.mi), `exact-rc` evaluates exponentials.
Add `--generic` to see `sdirk2` advance the same charge equations.
Try the [mixed buffer](../models/mixed/README.md) for nonlinear coupling.

## Source map

Start in `src/`. Use `python3 tools/guide.py where bdf.cpp` for related
checks and callers, or replace the filename with an identifier or diagnostic.

| Change | Start here | Follow through |
|---|---|---|
| Command or output | [main.cpp](../src/main.cpp), `cli_route.hpp`, `cli_help.hpp` | `*_cli.cpp`, `terminal.cpp`, `inspect.cpp`, `record.cpp`, `error_cli.cpp` |
| Parse a deck | [parser.cpp](../src/parser.cpp), `native_*`, `hierarchy.cpp`, `stitch.cpp` | `mi_reader.cpp`, `mi_elaborate.cpp`, `mi_experiment.cpp` for checked input |
| Bind or reuse | [frontend.cpp](../src/frontend.cpp), `circuit.hpp` | `session*`, `prepared.hpp`, `compiled_plan.cpp` |
| Device law | [device.cpp](../src/device.cpp), `constitutive.cpp` | `bipolar*`, `junction_diode*`, `behavior*`, `physics_*`, `bsim*`, `osdi*`, `compact_*` |
| Linear solve | [linear.cpp](../src/linear.cpp), `nodal_linear.cpp` | `system.hpp`, `csc.hpp`, `contact_*`, `stamp.hpp` |
| Bias or startup | [dc.cpp](../src/dc.cpp), `dc_*`, `bias.cpp` | `prebias.cpp`, `stack_charge.cpp`, `diagnose.cpp` |
| Direct integration | [transient.cpp](../src/transient.cpp), [bdf.cpp](../src/bdf.cpp) | `trajectory.cpp`, `corner.cpp`, `step_*`, `line.cpp`, `magnetics.cpp` |
| Structural shortcut | [simulate.cpp](../src/simulate.cpp), `regions*`, `quotient*` | `feed*`, `logic/`, `sram.cpp`, `rc_*`, `extracted.cpp`, `extraction/` |
| Frequency or ports | [ac.cpp](../src/ac.cpp), `ac_*` | `transfer.cpp`, `cascade*`, `scattering*`, `touchstone*`, `stb*`, `stability*` |
| Periodic response | [periodic.cpp](../src/periodic.cpp), `rf/` | `shooting*` for time-domain closure, PAC and noise |
| Noise or bounds | [noise.cpp](../src/noise.cpp), `noise_*` | `fault*`, `tolerance*`, `disturb*`, `skew.cpp`, `skew/` |
| Derivative | [sensitivity.cpp](../src/sensitivity.cpp) | `ac_sensitivity.cpp`, `parameter_gradient.cpp`, `gradient_cli.cpp` |
| Measurement | [meter.cpp](../src/meter.cpp), `query.hpp` | `settling.cpp`, `derived.cpp`, `result.hpp`, `trace.cpp`, `stats.hpp` |

Outside the engine, see the [Python API](python.md), [C interface](../lib/README.md)
and [host commands](interface.md#host-commands).

## Follow one request

1. **Bind.** [InputSpec and BoundCase](../src/frontend.hpp) turn
   [SPICE-style decks](native.md) and [checked components](language.md)
   into a [Circuit](../src/circuit.hpp). The [binding API](../tests/frontend/README.md)
   retains checked occurrence paths, typed dependencies, aliases and derived
   observations. Track instances by name. Model preparation may add private
   nodes and renumber branches.
2. **Reuse.** [Session](../src/session.cpp) owns the previous snapshot and
   setup. A borrowed native circuit expires on the next request. Copy
   results before comparing. See [cache invalidation](stream.md).
3. **Dispatch.** [simulate](../src/simulate.cpp) considers both circuit
   and observations. [Regions](../src/regions.cpp) sharing only ground
   can split. Check even unobserved regions. Samples and integrals distribute
   over subtraction. Peaks and crossings need [both responses](../tests/regions/README.md)
   on their combined drive knots or a joint solve. A method may decline
   before solving. Preserve failures after acceptance.
4. **Solve.** [DC](../src/dc.cpp) finds bias or consistent startup,
   [transient](../src/transient.cpp) advances the equations, [AC](../src/ac.cpp)
   linearizes at bias and [harmonic balance](../src/periodic.cpp) seeks
   periodic state.
5. **Measure.** [Meter](../src/meter.cpp) consumes accepted samples and
   supported [one-sided limits](../src/corner.cpp). Direct methods may
   reduce a continuous solution. [Derived observations](../src/derived.cpp)
   combine primitive answers and propagate missing inputs. Preserve order
   and units through [reporting](../src/main.cpp).

## Include the interface you use

Clients can include [mirch.hpp](../src/mirch.hpp). Inside Mirch choose
[circuit.hpp](../src/circuit.hpp) for assembled inputs, [analysis.hpp](../src/analysis.hpp)
for individual methods, [meter.hpp](../src/meter.hpp) for sampled measurements
and [result.hpp](../src/result.hpp) for direct answers.
[Linear](../src/linear.hpp) takes a [System](../src/system.hpp) independently
of the circuit and models. The compiler shares its [compressed column layout](../src/csc.hpp).

Build `make -sj4 out/mirch-core` first. To count recompilations in
that warm tree, run `make -n -W src/meter.hpp out/mirch-core | grep -c ' -c src/'`.
Repeat for `linear.hpp`, `system.hpp` or `circuit.hpp` under `src/`. Compare
using the same compiler and settings. Counts exclude linking and tests.

## Change the physical equations

Devices contribute current balance `F(x,t)`, charge or flux `Q(x)` and
their state derivatives `G` and `C`. Solve `F + dQ/dt = 0`. Positive current
flows from first terminal to second. Ground is −1. Branch variables follow
voltage unknowns. See [inductor flux sign](../src/device.cpp) and
[nonlinear charge](../src/bipolar.cpp).

Stamp in physical pin order, keeping structural zeros at cutoff and
duplicate derivatives for tied or grounded pins until assembly. Accumulate
absolute terminal flows separately for physical KCL. A tiny linear residual
can hide a device error.

[DevicePlan](../src/device_plan.hpp) borrows one bound circuit. The first
real state fixes ordered derivative destinations. Later evaluations fill
variable slots over a constant passive template, including in new buffers.
[Linear](../src/linear.cpp) can trust the layout token only while coordinates,
order and marked constants retain their identity. Rebind with a new plan.
[Test](../tests/device/check.cpp) tied pins, reversal, zeros and alternating buffers.

- Resolve model parameters in a [process adapter](pdk.md). Choose the
  [expression compiler](physics-ir.md) or a dedicated evaluator for the law.
- Update the reader, effective-value inspection, kernel and startup. Check
  method eligibility, step limits, storage, AC, noise and adjoints. Diagnose
  unsupported cases explicitly.
- Bias-dependent sparsity needs a fixed superset or reassembly. Internal
  state needs an explicit unknown or trial and rollback rules.
- Tangent reuse assumes explicit time dependence enters through known
  excitation. For time-dependent charge test constant voltage, where
  `d(C(t)V)/dt` can still be nonzero.

## Change the numerical method

Each [SDIRK stage](../tests/transient/README.md) uses `G + αC`. Reject
a step deliberately. After retry, check that the discarded trial leaves
the first edge, integrated current and terminal charge unchanged.
[Sensitivity](../src/sensitivity.cpp) uses accepted stage increments to
retain information lost in endpoint subtraction.

Define measurement units, window, event convention and missing status.
Separate sampled evidence from continuous exclusion. Unsupported methods
must decline or report an unresolved result. Test a window endpoint,
plateau, substep pulse and unrelated probe against the [meter cases](../tests/meter/README.md)
and [decision reversals](../bench/decision/README.md).

## Test a change

```sh
python3 tools/test.py --plan --changed
python3 tools/test.py device linear transient
make -s -j8 check
```

Start with [focused checks](../tools/testing.md). For changes across layers,
try a [combined experiment](integration.md) and [optional models](models.md).
Compare [speed at matched error](experiments.md) on a held-out topology.
