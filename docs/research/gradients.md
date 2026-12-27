# Sizing circuits with transient gradients

Can a script ask which transistor widths to change, then verify the predicted improvement with one fresh run? Target an 80-width delay gradient at least ten times faster than parallel centered differences at equal accuracy and hardware budget. Measure the crossover before choosing a method.

## An exact moving crossing

Drive two cascaded RC low-pass stages from a 0 to 1 V step at time zero. Insert an ideal unity-gain buffer between stages to prevent loading. Both capacitors are initially uncharged and equal to 1 nF. Use 1 kΩ then 2 kΩ. Call the independent time constants `a` and `b`.

Solving the second stage with the first stage's exponential input gives the normalized output

`y(t) = 1 − [b exp(−t/b) − a exp(−t/a)] / (b − a)`.

At `b = 2a` this simplifies to `(1 − exp(−t/b))²`. The first rising 0.25 V crossing occurs at `T = b ln(2)`, about 1.386294 µs. Differentiate the **unsimplified** expression using `dT/dp = −(∂y/∂p)/(∂y/∂t)` at the crossing. The two partials are `dT/da = 2 − 2 ln(2)` and `dT/db = 2 ln(2) − 1`. Check both to absolute error 0.0001. Varying both resistors together tests only `a dT/da + b dT/db = T` and can conceal two wrong answers.

## Separate solver error from derivative error

Compare [forward and discrete adjoint sensitivities](https://xyce.sandia.gov/files/xyce/Xyce_Users_Guide_7.6.pdf#page=132). Propagate one tangent per parameter for full waveforms. For one scalar objective, propagate its influence backward through the accepted steps, including interpolation and initialization. Compare a stored trajectory with [checkpoint replay](https://sundials.readthedocs.io/en/latest/idas/Mathematics_link.html). Check history, orders and events on replay. Force a rejected step across the crossing.

First freeze the accepted grid and compare with centered differences on that grid. Then rerun each perturbation with independent adaptive stepping. Refine step limits and perturbation sizes separately. Require agreement with the exact derivatives. A missing crossing, grazing contact or switch of selected edge needs an explicit status. Test the discontinuous [amplifier settling time](analog.md#settling-and-sensitivity).

## Close the optimization loop

Start with the [six-stage chain](sweeps.md), then grow to 40 stages with independent PMOS and NMOS widths. Minimize the mean of rising and falling propagation delays. Constrain the sum of supply energies over the two fixed windows to its initial value or less. Stay inside smooth model bins. Rebuild after topology changes.

Normalize widths, mean delay and energy sum by their starting values. Check each objective's gradient projected onto eight seeded unit directions against refined centered differences. Require absolute disagreement below 0.0001 plus 1% of the reference magnitude per projection. If the reference cannot resolve that limit, report the comparison as inconclusive.

Give each method the same optimizer and starting point. Verify every accepted design in a fresh, tighter solve. Reject apparent wins with wrong logic or violated constraints. Report [total script time](../experiments.md), replay cost, peak memory, failed evaluations and verified delay reduction.
