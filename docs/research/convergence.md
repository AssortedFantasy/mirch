# When a converged operating point is unstable

Connect a 1 pF capacitor and a behavioral current sink in parallel from node Q to ground. Set x = V(Q)/(1 V). The sink draws (1 mA)(x³ − x). Inject (1 mA)i into Q. Current balance gives τ dx/dt = i + x − x³ with τ = 1 ns. This one circuit separates three questions about convergence.

## Can the solver escape a cycle?

At i = 1/√2 the only DC root is x ≈ 1.25107862. From zero, full Newton steps alternate between 0 and −1/√2 in exact arithmetic. The update is (2x³ + i)/(3x² − 1). Test for a near repeat with a large residual. Include drive offsets of ±0.001 and a start at 1 V to catch a detector tuned to this cycle alone.

Compare ordinary Newton, damping, temporary shunt conductance and a source ramp. Try a policy that switches on a repeated iterate or stalled residual and restores the last accepted state before retrying. Compare with the fallback sequences documented for [ngspice](https://ngspice.sourceforge.io/docs/ngspice-43-manual.pdf#page=305) and [Xyce](https://xyce.sandia.gov/files/xyce/Xyce_Users_Guide_7.7.pdf#page=173). Verify actual settings for each build. Score the original circuit at full drive with all temporary aids removed.

## Which branch did it find?

Sweep i from −0.5 to +0.5 and back, reusing each solution. Repeat with fresh starts at −1, 0 and 1 V. Independently bracket roots on [−2, 2] split at x = ±1/√3. Check the endpoints explicitly. The folds occur at i = ∓2/(3√3). Probe both sides of each fold at offsets of 0.00001. Compare with [arclength continuation](https://xyce.sandia.gov/files/xyce/Xyce_Users_Guide_7.7.pdf#page=151) tracking both turns. Record branch changes separately from solver failures. Only a branch-tracing request requires following a particular branch.

## Will the state persist?

At i = 0 the linear growth rate (1 − 3x²)/τ makes ±1 stable and zero unstable. Release the capacitor at zero and at ±1 nV without a DC solve. Zero stays zero ideally. Each kick reaches the same-sign 100 mV threshold at (τ/2) ln[(x₀⁻² − 1)/99] ≈ 18.42571 ns. Tighten controls well below 1 nV and 1 pA and refine steps until timing stabilizes. Compare [analog regeneration](analog.md) and [SRAM write margins](sram.md).

Propose 1 µV root error, 1 nA original DC imbalance and 10 ps crossing error. Compare [total time](../experiments.md) including retries and failures. On failure report Q, drive, seed, residual in amperes, last update, fallback stage and a replay command.
