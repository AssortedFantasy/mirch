# When does reusable setup pay off?

[The 266-case comparison](../../bench/cell/README.md) covers load, geometry, structure and both edge directions.

Suppose two engines produce equally accurate results. A spends 24 ms preparing a circuit and 0.10 ms per solve. B spends 4 ms and 0.35 ms respectively. Timing only solves picks A. For 64 sizes B wins, 26.4 versus 30.4 ms. They tie at 80 sizes. Measure the crossover again as the number of distinct topologies grows. These figures are illustrative.

## Separate sizing from rewiring

Use six identical CMOS inverters at 1.8 V, typical process, 25 °C, with 10 fF at the output. Start at DC equilibrium. Apply one full linear input transition lasting 100 ps starting at 1 ns. Stop at 10 ns. Run each polarity separately.

- **Sizing.** Sweep both widths of the final stage together through 64 equally spaced multipliers from 0.9 to 1.1. Select nominal widths that stay inside their respective model bins.
- **Rewiring.** Repeat those multipliers, alternating six and eight stages. Insert two stages before the final pair. Confirm every 6 → 8 → 6 edit by inspecting connectivity and probing the new internal nodes. Run a separate 10 → 40 → 10 fF load test.

Measure delay from the input midpoint to the last expected-direction output midpoint crossing, output slew between 20% and 80%, and supply energy over the full window. Check final logic and crossing counts. Start with limits of 1 ps plus 0.5% for timing and 0.01 fJ plus 1% for energy against independently refined results.

## Characterize both NAND inputs

Pin the [SKY130 NAND2](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_sc_hd/main/cells/nand2/sky130_fd_sc_hd__nand2_1.spice) and [model library](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_pr/main/models/sky130.lib.spice) using the [inverter procedure](pdk.md). Verify body connections against transistor terminals. Toggle one input with the other high. Use the same timing window as the chain. Cross two inputs, two directions, three corners (SS, TT, FF), three supplies (1.70, 1.75, 1.80 V), three temperatures (0, 25, 85 °C), seven ramp durations (10–640 ps by doubling) and seven loads (1–64 fF by doubling).

Require 5,292 distinct results. Keep unsupported cases visible. Use [published timing tables](https://raw.githubusercontent.com/google/skywater-pdk-libs-sky130_fd_sc_hd/main/cells/nand2/sky130_fd_sc_hd__nand2_1__tt_025C_1v80.lib.json) as a cross-check only after matching thresholds, loading and stimulus.

## Try to break reuse

Test sharing parsed libraries across workers and symbolic work per topology while keeping integration history private. Change a nested include at the same path, cross a width bin, swap temperature, then move the measurement window past the event. Undo each edit independently. Compare every result and status with a fresh process, including after a failed solve.

Use [whole-script timing](../experiments.md). Allow [ngspice loops](https://ngspice.sourceforge.io/ngspice-control-language-tutorial.html) and [Xyce table sweeps](https://xyce.sandia.gov/files/xyce/Xyce_Users_Guide_7.7.pdf#page=83) wherever equivalent. Compare ordered online requests separately from reorderable batches. Charge grouping, library loading, worker startup and restoring result order. Report first answer, total time, peak memory and stale results. A stale answer disqualifies that reuse policy.
