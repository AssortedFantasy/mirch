# How much digital work can we skip?

[Repeated-bank measurements](../../tests/quotient/README.md) isolate synchronized activity, including cases that defeat folding.

One input edge can switch every carry in an adder. Two simultaneous operand
changes can leave its sum unchanged. Test device bypass at fixed topology
before combining it with local time steps.

## Generate three controls

1. **Chain.** Drive six [inverters](pdk.md) with a 100 ps linear edge starting
   at 1 ns. Run to 10 ns for each polarity. Repeat at 10, 40, then 10 fF output
   load. Separately [change the stage count](sweeps.md) from six to eight and
   back. Compare each return with a fresh run.
2. **Isolated edges.** Build unsigned 2-, 4-, 8- and 16-bit ripple adders with
   carry-in low and Wallace multipliers starting at four bits. For width
   `n`, set `H = 2^(n−1)` and `M = 2^n−1`. Hold A at M. Cycle B through
   `0 → 1 → 1+H → H → 0`. Each edge flips one input. The first propagates
   carry through every stage. Products M and HM cover bits 0 through 2n−2
   between them. The product at 1+H sets bit 2n−1. Returning to zero ensures
   every product bit transitions both ways. Check each sum and carry too.
3. **Activity contrast.** Repeat with A zero, then exchange operand roles.
   For the [dense trace](sparse.md), alternate (0,0) and (M,M) twice with
   simultaneous ramps. Match window count, slew and settling time across
   traces. For longer traces start at zero and flip one input per window
   in seeded, shuffled passes over all operand bits. Save the realized order.
   Repeat the four-bit adder with interconnect parasitics.

Emit stable instance paths, netlist and model hashes, waveforms, expected
integers and a per-output edge coverage report. Check the generator against
exhaustive four-bit arithmetic before timing. Freeze windows after reference
refinement. For each expected transition, measure from launch midpoint to
the last expected-direction half-supply crossing and report 20–80% slew.
When an output should stay put, record glitches without assigning a delay.
Report missing events, wrong final rails and full-window supply energy.

## Challenge the optimization

[Quarles, §2.5.1](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1989/Archive/ERL-89-42.pdf#page=46)
describes device bypass and its overhead on active circuits. Try reusing
current and charge linearizations inside Newton iterations when terminal
changes and predicted contributions are small. Rebuild history terms for
the actual step. Before acceptance reevaluate every device, verify the full
residual and charge history, and continue full Newton iterations on mismatch.
Discard tentative state on rejection.

Use a separate model valid near threshold. Couple an opposite edge through
0.2 fF to the third stage output. Sweep skew through coincidence and seek a
delay shift without an extra logic transition. Check the peak disturbance on
an otherwise quiet node too. As in [SRAM](sram.md), count nonsupply
nodes swinging ≥0.1 VDD per window and full evaluations per eligible device
visit, including retries and final checks.

Target twice the [end-to-end throughput](../experiments.md) of the fastest
passing ngspice or Xyce on sparse traces. Compare bypass on and off. Require
matching bits and crossing counts and apply the [timing and energy budgets](sweeps.md).
Disable bypass where dense overhead exceeds 5%.
