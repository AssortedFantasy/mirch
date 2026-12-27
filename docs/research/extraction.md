# Extracted RC networks

[Continuous RC queries](../../tests/modal/README.md) and [AC ladder comparisons](../../tests/ac/README.md) test two different ways to remove work.

Can a million passive nodes cost less to simulate than the few thousand transistors driving them? Measure the crossover between whole-circuit sparse solves, exact elimination and passive approximation as the number of ports grows. A port is a connection to the rest of the circuit. Counting only requested outputs can vastly understate the number of ports.

## A coupling error that equal inputs hide

Use two [RC branches](../experiments.md#first-experiment), each with a 1 kΩ series resistor and a grounded 1 nF capacitor. Add 0.5 nF between outputs A and B. Start uncharged. At time zero step the input of A from 0 to 1 V and hold the input of B at 0 V. Observe through 5 µs.

Adding and subtracting the node equations gives two independent modes. With `u = t / (1 µs)` and voltages in volts,

- `A + B = 1 − exp(−u)` because coupling current cancels in the sum.
- `A − B = 1 − exp(−u/2)` because the difference sees twice the coupling capacitance in addition to the grounded capacitor.

A crosses 0.5 V at 962.424 ns. B peaks at 125 mV at `u = 2 ln(2)`. Propose 1 ns crossing and 1 mV peak budgets. Step both inputs together as a control. Removing the coupling capacitor must leave this control unchanged while eliminating the single-input victim pulse.

## Competing approaches

1. **Exact elimination.** Keep nonlinear terminals at the boundary. For passive interior nodes I and ports P, form the [Schur complement](https://www.osti.gov/servlets/purl/1140710#page=5) `A_PP − A_PI solve(A_II, A_IP)` and transform the right-hand side too. Recover internal states for history and requested probes. Reuse the interior factor across Newton iterations only while its numeric block `G_II + αC_II` is unchanged. Replay both stimuli on the same fixed grid to isolate changes in the right-hand side. Refresh history contributions on every step. Change step size and integration order, force a retry and compare with fresh [factorizations](../numerics.md). Fall back to the full system for singular interiors.
2. **Approximate reduction.** Test [PRIMA](https://www2.ee.washington.edu/research/ssrl/workspace/mor/public/biblio/prima.pdf#page=4) against partitioned [TurboMOR](https://arxiv.org/abs/1507.00219) at high port counts. Congruence preserves positive semidefinite RC matrices. Passivity alone cannot guarantee timing accuracy. Raise the order or retain the original network if a fast edge exposes a missed pulse.

## Scale and decide

Grow to 1,024 adjacent ladders of 1,024 sections. Divide each resistance and capacitance by the section count and couple neighboring ladders at corresponding taps. Add nonlinear drivers and vary receiver count independently of probe count. Challenge each method with staggered edges and opposing transitions. Compare against refined unreduced Xyce runs and the full KLU path. Track delay, peak crosstalk, port charge, memory, fill and [total script time](../experiments.md), including reduction and reconstruction. Report how many repeated runs repay setup at matched error and where dense port coupling erases the gain.
