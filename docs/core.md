# Working on the simulator

The [filter](../examples/filter.mi) is a short path through the system.
Try `out/mirch run examples/filter.mi --experiment charge --explain`,
then add `--generic`. The first can use an exponential. The second
assembles the same physical circuit and advances its charge equations.
For a coupled nonlinear path use [this mixed buffer](../models/mixed/README.md).

## Follow one request

1. [InputSpec and BoundCase](../src/frontend.hpp) bind one request.
   [SPICE-style decks](native.md) and [checked components](language.md)
   produce the same [Circuit](../src/mirch.hpp). Checked designs keep
   occurrence paths, typed parameter dependencies, aliases and derived
   observations alongside it. Use the [binding API](../tests/frontend/README.md)
   for tool-specific questions. An instance name survives a solver's
   renumbering. An index in a reduced system has only local meaning.
2. [Session](../src/session.cpp) owns the previous snapshot and reusable
   setup. A borrowed native circuit expires on the next request. For a
   comparison, copy out results or keep separate ownership. Read the
   [stream contract](stream.md) before changing cache invalidation.
   Model preparation may add private nodes and move branch indices.
3. [simulate](../src/simulate.cpp) chooses a path for the physical system
   and observations. [Independent regions](../src/regions.cpp) split
   components sharing only ground. Every component is checked, even if
   unobserved. A sample or integral distributes over subtraction. A peak
   or crossing can use [two scalar responses](../tests/regions/README.md)
   on the union of their drive knots, or require a joint solve. A
   specialized evaluator may decline before solving. Preserve a genuine
   failure after it accepts the problem.
4. [DC](../src/dc.cpp) obtains bias or a consistent initial state.
   [Transient integration](../src/transient.cpp) advances the physical
   equations. [AC](../src/ac.cpp) linearizes them at the operating point.
   [Harmonic balance](../src/periodic.cpp) seeks a periodic state.
5. [Meter](../src/meter.cpp) consumes accepted samples, including
   [one-sided limits](../src/corner.cpp) for supported jumps. Direct
   methods can reduce a continuous solution instead. [Derived observations](../src/derived.cpp)
   combine identified primitive answers and propagate missing inputs.
   Keep result order and units intact through [reporting](../src/main.cpp).

For a change that crosses these layers, choose a [combined
experiment](integration.md) and verify its assumptions first. A
[process adapter](pdk.md) resolves model parameters outside the solver.
A new model law can use the [expression compiler](physics-ir.md) or a
separate evaluator when its state and equations require one.

## Change the physical equations

A device contributes current balance `F(x,t)`, stored charge or flux
`Q(x)`, and their partial derivatives `G` and `C`. The equation is
`F + dQ/dt = 0`. A positive current leaves the first terminal for the
second. Ground has index −1. Branch variables follow voltage unknowns.
Look at the inductor in [device.cpp](../src/device.cpp) for the negative
flux sign and [bipolar.cpp](../src/bipolar.cpp) for a nonlinear charge law.

Write contributions in physical pin order, including structural zeros at
cutoff. A terminal can be grounded or tied to another terminal. Keep
duplicate derivatives until assembly, and accumulate absolute terminal
flows separately for the physical KCL check. A small linear residual can
coexist with an unacceptable error in the device equations.

[DevicePlan](../src/device_plan.hpp) borrows a circuit after binding.
The first real state records ordered derivative destinations. Subsequent
evaluations reuse constant passive coefficients and write the variable
slots. A new output buffer starts from the same template. The
[linear solver](../src/linear.cpp) can trust the layout token only while
the ordered coordinates and every marked constant retain their identity.
A new binding gets a new plan. Tied pins, reversal, zero values, alternating
buffers and a fresh plan are exercised in [the device tests](../tests/device/check.cpp).

For another device, update the reader, effective-value inspection, physical
kernel and startup rules together. Audit every specialized eligibility
check for the new kind. Review time-step limits, initialization, storage
classification, AC, noise and adjoints explicitly. A new model can start
with the general path and clear unsupported diagnostics elsewhere.
A bias-dependent sparsity pattern needs a fixed superset or reassembly.
A dynamic internal state needs an explicit numerical unknown or trial
and rollback rules. Time-dependent charge would also change how stages
reuse an accepted tangent. The present reuse assumes explicit time
dependence enters through known excitation. Test at constant terminal
voltage, where `d(C(t)V)/dt` can still be nonzero.

## Change the numerical method

Each SDIRK stage solves a system involving `G + αC`. The
[transient notes](../tests/transient/README.md) give the step and error
controls. Updates become observable only after acceptance. In particular,
retry an intentionally rejected step and check that the first new edge,
integrated current and terminal charge are independent of the discarded
trial. [Sensitivity](../src/sensitivity.cpp) uses the accepted stage
increments, which can retain information lost in endpoint subtraction.

A new measurement needs an explicit unit, window, event convention and
missing-result behavior. Separate sampled evidence from continuous
exclusion. A solver that does not implement the new semantics must decline
or produce an explicit unresolved status. Try an event at a window end,
a plateau, a pulse shorter than one accepted step and an added probe on
an unrelated region. The [meter cases](../tests/meter/README.md) and
[decision reversals](../bench/decision/README.md) are useful starting points.

## Test a change

```sh
python3 tools/test.py --plan --changed
python3 tools/test.py device linear transient
make -s -j8 check
```

The [focused runner](../tools/testing.md) selects tests for iteration.
Use [the optional model checks](models.md) for changes to common device,
solver or binding code. For performance work compare the same engineering
question on an unmodified build and your revision. Hold out a different
topology, preserve full results and include failed cases in the comparison.
See [workflows](workflow.md) and [evidence](evidence.md).
