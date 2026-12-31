# Differentiate a measurement

Use `mirch sensitivity` with [checked experiments](language.md)
or [SPICE-style decks](native.md). Text output normally estimates
the local effect of a 1% increase, listing up to three of the largest
effects per answer. With `--wrt` and a nonpositive nominal value, read
the SI derivative instead. Without `--wrt`, threshold shifts use +1 mV.
`--json` returns all available partials in
SI units. For example, `results.t50.derivatives["Mn1.w"]` is in seconds
per metre. Multiply by `parameters["Mn1.w"]` for the change per fractional
width change. Timing differences and delivered energy inherit the statuses
and derivatives of the named observations they use. For a checked design,
`--wrt NAME` follows a single named override through all its uses.
In a native deck, `--wrt R1.r`, `--wrt Mn1.w` or `--wrt ac.freq`
selects one resolved coordinate. Device lookup is case insensitive.
Use `--wrt` with a [top-level native parameter](../tests/gradients/shared.md)
to follow its full binding. Transient perturbations can reuse the nominal
BDF step times while checking each circuit independently.
Constant sources use `.dc`, AC excitation amplitudes use `.ac` and
controlled E, G, F and H sources use `.gain` in DC, AC and SDIRK2
transients. A selected edit requests only the compact geometry stencils
on its path. For DC, [device current and absorbed power](../tests/current_adjoint/README.md)
include the direct response to the edit even under an ideal voltage clamp.

```sh
make -j8
out/mirch sensitivity examples/filter.mi --experiment charge
out/mirch sensitivity tests/gradients/buffered.cir --json
out/mirch sensitivity examples/cell/mirror.cir Vcopy.dc=-10m
out/mirch sensitivity --feed examples/cell/chain.cir C6.c=40f --explain
python3 tools/test.py gradients
```

## Check the coordinate

On [this divider](../bench/noise/divider.cir) the output is
`R2/(R1+R2)` volts. Both resistors are 10 kΩ. The derivative with
respect to R1 is −25 µV/Ω. A 1% increase predicts a drop of 2.5 mV.
Check the sign and units before using a gradient in a search.

```sh
out/mirch sensitivity bench/noise/divider.cir --wrt R1.r --json
out/mirch run bench/noise/divider.cir R1.r=10.1k
```

Compare positive and negative edits at more than one size. For a delay,
confirm that both edits select the same crossing. For an extremum,
a change in the winning peak can make the local slope misleading.
Check the status of the derivative as well as the nominal measurement.

`inconsistent_parameter_slopes` means the estimates from different
edit sizes or sides disagree. When a shared width changes several
transistors, try the same request with `tran.rtol=1e-6` and then
`tran.rtol=1e-7`. Confirm that the slope stabilizes and check
`stencil_disagreement` before using it. A corner or a change of
crossing can keep the derivative unresolved even with finer steps.

Use `--delvto` for signed MOS threshold shifts. Use `--compact-geometry`
to require geometry derivatives or `--no-compact-geometry` to omit them.
For scripts see [Python Jacobians](stream.md#read-a-jacobian-from-python)
and [design edits](stream.md#differentiate-a-design-edit).
For solver details and independent replays see the
[gradient experiments](../bench/gradients/README.md).
