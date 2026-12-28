# Power conversion across timescales

[The ideal buck experiment](../../lab/periodic/README.md) bounds extrema across a billion cycles.
The [closed-loop buck](../../bench/power/README.md#which-buck-passes-both-line-corners) shows how five late cycles can suggest 105% efficiency.

Can Mirch skip thousands of nearly repeating switching cycles and still catch a load change one nanosecond after a gate command? Compare against full transients in ngspice and Xyce. Include [LTspice](https://wiki.analog.com/university/courses/electronics/buck_converter_basics) where available, using the same circuit and device equations. Keep vendor-only models in a separate compatibility trial.

## A buck converter with an independent solution

Drive a 10 µH inductor from an ideal switching node. Connect 22 µF and 2.4 Ω in parallel from the output to ground. Every 2 µs, drive the node at 12 V for 0.8 µs and 0 V for 1.2 µs. Use instantaneous transitions and zero parasitics. Start at the rising edge with 1.711895419 A flowing toward the output and 4.799107002 V on the capacitor. Run 100 cycles. Where a simulator requires finite edges, integrate the actual ramps in the reference.

For each constant drive `u`, propagate `x = (i, v)` over duration `h` as `b + exp(Ah)(x − b)`, with `b = (u/R, u)` and `A = [[0, −1/L], [1/C, −1/(RC)]]`. Solve for the fixed point of the two successive maps to regenerate the initial state. Find voltage extrema inside each interval where `i = v/R`.

| Per-cycle check | Analytic prediction | Proposed error limit |
|---|---:|---:|
| Mean output by inductor volt-second balance | 4.8 V | 100 µV |
| Peak-to-peak output ripple | 6.54843 mV | 50 µV |
| Peak current at the falling edge | 2.288105 A | 1 mA |

Sampling only at switching edges gives about 40 µV of apparent ripple. A solver can preserve the mean almost perfectly while missing both extrema.

## Challenge cycle skipping

Replace the ideal drive with a synchronous MOS pair. Pin model cards, parasitics, 2 ns gate ramps and 20 ns dead time. Set initial duty to 0.4. Each cycle add `0.0002 × (4.8 − mean output in volts)` to duty, clamped to 0.1–0.8. Simulate 10 ms. At 4 ms plus 801 ns, connect another 2.4 Ω load for 2 ms. Repeat with the event 1 ns after the actual falling command using a schedule frozen from a refined reference.

Test [envelope following](https://emsg.mit.edu/wp-content/uploads/2016/07/2_An-Envelope-Following-Approach-to-Switching-Power-Converter-Simulation.pdf) against resolving every cycle. Stop jumps before load changes. Resolve consecutive cycles around disturbances and compare odd and even cycles for period doubling. Restore the last trusted state and shorten the jump if the switching sequence changes.

Measure recovery from each load change until the cycle mean stays within 1% of 4.8 V for 20 consecutive cycles. Flag missing recovery. Target agreement with refined transients to one cycle on recovery, 1 mV on droop, 50 µV on ripple and 1% on integrated switch energy. Include gate supplies and stored energy changes in the energy balance. Seek a tenfold [end-to-end improvement](../experiments.md) at matched error, counting correction and replay time.
