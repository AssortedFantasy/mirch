# Metamorphic tests for an RC step

[Metamorphic testing](https://arxiv.org/abs/2002.12543) turns one working circuit into related cases. Predict what each edit should change before simulating it. Two runs can share a bug, so keep the independent [analytic checks](experiments.md) on every case.

Drive a 1 kΩ resistor with an ideal 0 to 1 V step at time zero. Connect an initially uncharged 1 nF capacitor from the output to ground. Over 0–5 µs, measure the first rising 0.5 V crossing and the output at 1 µs. The [RC response](https://ocw.mit.edu/courses/6-002-circuits-and-electronics-spring-2007/93f7f25de3c5baf4c514b8add531fa3f_6002_l13.pdf) predicts 693.15 ns and 632.12 mV. Use full precision in the checker.

## Change one thing at a time

1. **Split the capacitor.** Replace it with two ideal 500 pF capacitors on the same terminals, both initially at 0 V. Their currents add. The crossing and sampled voltage should stay the same.
2. **Duplicate the branch.** Start from the original. Add an identical RC branch with a distinct output, sharing only the ideal source and ground. Both outputs must reproduce the original measurements. The current leaving the source’s positive terminal at 1 µs doubles. For `N` branches check that total against `N × exp(-1) mA` within `N × 1 µA`. This catches a missing branch even if the output probes alias each other.
3. **Challenge the checker.** In the split case change one capacitor to 750 pF. The new 1.25 nF total predicts 866.43 ns and 550.67 mV. Require both the new analytic checks to pass and the original equivalence checks to reject the pair.

Compare measurements at matching physical times across runs. Allow 1 ns and 1 mV per analytic check. Flag equivalent pairs differing by more than those limits for sensitivity review, even when each passes separately.

Count missing, nonfinite or unconverged results as failures, including for the negative control. Keep both inputs, settings and probe mapping. Report the edit, failing measurement, observed difference, limit and replay command.
