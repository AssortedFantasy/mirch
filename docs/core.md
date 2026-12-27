# Working on the simulator

Run `out/mirch run examples/filter.mi --experiment charge --explain`.
With the [filter](../examples/filter.mi), `exact-rc` evaluates exponentials.
Add `--generic` to see `sdirk2` advance the same charge equations.
Try the [mixed buffer](../models/mixed/README.md) for nonlinear coupling.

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

Check rebuild scope in a warm tree with
`make -n -W src/meter.hpp out/mirch-core | grep -c ' -c src/'`.
Before this split, editing Meter, Linear or System in `src/mirch.hpp` invalidated
93 of 97 core objects. After splitting these interfaces the counts were
12, 34 and 42. Circuit edits still reached 87 objects. Counts exclude
linking, test drivers and optional builds.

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
