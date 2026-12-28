# How much charge left the supply?

```sh
out/mirch run examples/filter.mi --experiment charge --stage-charge --explain
python3 tests/stage_charge/check.py out/mirch
```

Use `--stage-charge` with at least one full-window integral of the current
through an independent voltage source connected to ground. It works on
checked and native transients and streams. Each current integral must meet
these conditions. Other measurements use the ordinary accepted endpoints.
Prebias, transmission lines, traces and sensitivity runs are unsupported.
The recorded strategy is `stage-charge` and the method is `sdirk2-charge`.

For step size h and γ = 1 − 1/√2, the stage equations for dQ/dt = −F give

```text
Q₁ − Q₀ = −h γ F₁
Q₂ − Q₀ = −h [(1−γ) F₁ + γ F₂]
```

The current integral accumulates h [(1−γ) i₁ + γ i₂] once per accepted
step. The two currents are the raw SDIRK stage values before any pointwise
current projection. At a grounded source, the static residual F contains
the signed source current plus the currents from other conducting paths.
Its weighted contribution matches the change in stored charge up to the
KCL residual. Displacement contributions therefore cancel at shared
endpoints. Conduction still needs numerical quadrature.

For nonlinear storage without projection, the step test removes the
displacement contribution from the interpolation defect of each such
source current. The same subtraction gives a scale from conduction alone.
A large stationary charge can otherwise hide a small AC load. Contact
currents cancel by summing the external and intrinsic balances when the
model identifies the pair. Asking for a source-current point, extremum or
crossing retains the ordinary interpolation check too. Every branch
remains in both Newton systems and the independent endpoint KCL checks.

The ordinary sampled meter also needs this conduction test when a query
reads a grounded voltage source, including a sensor in an untapped chain.
With a nonlinear junction and a fixed 1 mF load at 0.2 V, integrate a
1 mA, 1 MHz sine over its first quarter cycle. The answer is
`−1 mA / (2π × 1 MHz)` or −159.154943 pC. The direct grounded driver
at `e989348` took four steps and returned −157.222803 pC. Checking the
conduction current gives −159.154493 pC in 268 steps. The sampled
integral still uses the meter's usual interpolation. This test does
not apply to floating drives or enforce extra precision on unrequested
current traces.

The [tests](check.py) include opposite source orientations, rejected steps,
projected ramp currents, a nonlinear junction charge, a sinusoidal load
next to large stationary charge and derived energy after a live edit.
The method controls local errors. Refine the tolerances and step cap when
charge nearly cancels or a timing decision is close.
