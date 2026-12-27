# Core design trials

## Current decision

Mirch uses C++20, a single charge and current stamping interface, and a
small Make build. Contiguous arrays, explicit ownership of device state,
numerical library interoperability and direct linkage to C compact models
were useful immediately. The standard build has no third-party runtime
dependency beyond the compiler runtime. We have no matched Rust performance
trial. Reopen this decision if lifetime bugs recur at model or reuse
boundaries, if compile latency obstructs experiments, or if a matched
change demonstrates lower maintenance cost in another language.
[Build and checks](../README.md) cover the current decision.

Two choices remain open. How should a device describe its physics? Which language lets contributors change that description safely and keep simulations fast? Test them separately so an algorithm change cannot masquerade as a language advantage.

## One device description across analyses

Try the [Xyce formulation, §§2.1–2.3](https://xyce.sandia.gov/files/xyce/documentation/AppNote-GenExt.pdf#page=13) alongside direct assembly of each analysis's equations. For unknown voltages, branch currents and internal variables `x`, solve `F(x) + dQ(x)/dt − B(t) = 0`. Devices contribute static terms `F`, stored charge or flux `Q`, and excitation `B`. Test whether shared equations and derivatives reduce duplicate work without adding costly per-device calls.

For the [RC step](experiments.md#first-experiment), eliminate the known input voltage `u`. At the output `v`, the terms are `F = v/R`, `Q = Cv` and `B = u/R`. All three terms in the balance have units of current.

| Trial | Independent check |
|---|---|
| DC and small-signal AC | At equilibrium `v = u`. Linearization gives `v̂/û = 1/(1 + jωRC)`. Check both components at `ω = 1/(RC)`, where the gain is `0.5 − 0.5j`. |
| Transient | Start uncharged. For one backward Euler step of length `h`, expect `v_new = (h u_new + RC v_old)/(h + RC)`. Refine against the exact exponential. |
| Events and rejection | Move the source step to a known interior time. Force a rejected attempt past the half-rise crossing. Expect exactly one reported crossing, delayed by `RC ln(2)` from the step within the timing budget. Compare history with a [clean retry](numerics.md). |
| Gradients | For the same crossing, `dt/dR = C ln(2)` at fixed C. Compare forward sensitivities and centered perturbations as the time grid and perturbation size shrink. Flag a missing crossing as undefined. Later compare adjoint cost and saved history as the parameter count grows. |
| Conditioning | Tie two nodes together with a large conductance `G`. Feed one from 1 V and the other from ground through equal resistances `R`. Series division gives a voltage difference of `1 V / (1 + 2RG)`. Sweep `G` and track [backward error](numerics.md) separately. |

Repeat with a voltage-dependent charge law. Check its slope against finite differences. Measure the changes needed to add a new integration rule without rewriting devices.

## Rust and C++

Rust is an appealing starting hypothesis for safety and compiler feedback. A C++ implementation could expose integration or performance costs. If a comparison would change a real decision, use the same input cases, algorithms, solver library, precision and [observable behavior](interface.md). A scalar path helps isolate language costs.

- **Development.** Ask a fresh contributor to add the charge law and diagnose a stale reference after a topology edit. Record clean and incremental build times, edit-to-passing-test time, diagnostic quality, defects missed and review effort.
- **Execution.** Compare [all three scripted paths](experiments.md#three-scripted-paths) at matched error. Include peak memory, setup and time inside foreign libraries. Repeat on ARM when available.
- **Specialization.** Isolate unsafe code and foreign calls. Document ownership, lifetimes, alignment and aliasing. Check AVX dispatch, short tails and unsupported CPUs against the portable implementation. Include transfers in GPU trials.

Publish the smallest reproducible comparison, the deciding tradeoff and evidence that would reverse the choice. Recheck it on nonlinear [device models](models.md) before generalizing.
