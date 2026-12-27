# When can a quiet region take longer steps?

Test whether a large inactive region can advance cheaply while a small region switches. The hardest case is a region that looks quiet at both ends of a step but experiences a damaging excursion in between.

## A pulse with zero net charge

Use the [two coupled RC branches](extraction.md). Each branch has 1 kΩ and 1 nF, with 0.5 nF between outputs A and B. Start uncharged. Keep input B grounded. Drive input A to 1 V at 0.2 µs and back to zero at 0.3 µs. Propose a 1 µs synchronization window and shift the pulse across its boundary on repeats.

For elapsed time `u` in microseconds since the rising edge, the victim response in volts to a sustained step is `b(u) = (exp(−u/2) − exp(−u))/2` for nonnegative u and zero otherwise. Superposition gives `B = b(u) − b(u − 0.1)`. The positive peak occurs at the falling edge and measures **23.196 mV**. The coupling capacitor has transferred **24.385 pC** toward B by then, from `0.5 nF × (A − B)`. The reverse transfer cancels this as the network settles.

An endpoint-only exchange of source values over the first window sees no pulse. Require this deliberate failure to miss both targets. Propose budgets of 1 mV on peak voltage and 0.25 pC on each signed transfer, accounting for remaining charge at finite stop time.

## Compete on the same circuit

1. **Global adaptive grid.** Tune tolerances, step ceiling and [device bypass](activity.md). Keep both source edges as breakpoints. Compare with ngspice and Xyce.
2. **Asynchronous steps.** Let partitions advance independently using predicted boundary values. Synchronize at known input edges. Reconcile interface charge and compare boundary predictions at interior samples whenever a neighbor catches up. Vary interpolation order and compare against [a coupled coarse solve with active-region refinement](https://pure.tue.nl/ws/files/2054875/602213.pdf).
3. **[Waveform relaxation](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1982/9614.html).** Iterate over the same window, exchanging complete boundary waveforms. Compare simultaneous and sequential updates. Check changes between iterations and current balance on the union of both grids. Independently halve local steps to detect convergence to an inaccurate waveform.

On a missed event, excessive mismatch or stalled iteration, restore both histories and pending events. Retry together on the global grid. Count discarded work.

## Find the crossover

Sweep victim resistance from 1 to 1,000 kΩ independently of coupling from 0 to 1 nF. Recompute references by matrix exponential for each linear case. Grow the quiet region through [half-selected SRAM cells](sram.md), then test [buck ripple between switching edges](power.md). Record active fraction, interface size, retries and iterations. Accept a local method only where [total time at matched error](../experiments.md) beats the tuned global run including partitioning and recovery. Keep the smallest failure and the point where synchronization consumes all savings.
