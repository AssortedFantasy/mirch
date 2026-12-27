# SRAM under partial writes

Can Mirch skip quiet cells without missing a neighbor's upset? A write also
activates the [half-selected cells](https://ietresearch.onlinelibrary.wiley.com/doi/full/10.1049/iet-cds.2017.0227)
on the same wordline. Their stored bits may survive while their voltages move
substantially. Test a [dynamic write boundary](https://www.cecs.uci.edu/~papers/iccad08/PDFs/Papers/05C.1.pdf#page=3)
by shortening the pulse and checking what survives after release.

## A four-cell experiment

Build a 2 × 2 array at 1 V and 27 °C. Each cell has two cross-coupled CMOS
inverters and two NMOS access devices connecting Q and its complement to a
column's bitline pair. Share one wordline per row. Tie bodies to their rails.

- Use synthetic Level 1 MOS devices at nominal temperature. Set NMOS/PMOS
  thresholds to +0.3/−0.3 V and KP to 100/50 µA/V². Use 1 µm lengths and
  4/2/1 µm widths for pull-down/access/pull-up. Omit body effect, channel
  modulation and intrinsic capacitances. Add 2 fF per storage node and 20 fF
  per bitline to ground.
- Initialize Q to rows `01` and `10` at the rails with complementary partners.
  Start all bitlines at 1 V. Skip DC initialization.
  Hold all wordlines low for 2 ns. Read row zero,
  write a one to its first column, then read it again. Expect rows `11`
  and `10`. Repeat with all data inverted.
- Before each access precharge every bitline to 1 V through 100 Ω for 1 ns.
  Disconnect precharge. Only during writes drive the selected pair through
  100 Ω to complementary rails. After 100 ps raise the addressed wordline
  with a 10 ps ramp, hold for 2 ns and lower over 10 ps. Release drivers
  100 ps later. Hold for 2 ns.

## Checks and scaling

After each nominal hold require every storage node within 0.1 V of its expected rail.
Measure the peak rise of the half-selected low node and read delay from
wordline midpoint to the first correctly signed 100 mV bitline differential.
Propose 2 mV and 2 ps error limits. A missing read crossing fails.

Sweep write plateaus from 0 to 200 ps in 10 ps increments.
Refine every transition between success and failure to
1 ps. Score the selected node after hold and again after readback. Distinguish
a failed write, a destructive read, an upset elsewhere and an unresolved
state. Require matching classifications outside those brackets against
refined ngspice and Xyce runs. Investigate disagreements before ranking.

Add 0.2 fF from each bitline to its associated storage node in every row.
Repeat with [matched process models](../models.md) to expose leakage. Grow
rows and columns independently. Compare repeated and rotating addresses,
single-column and whole-row inversion, and [dense logic](activity.md).
Report the fraction of nonsupply nodes swinging at least 0.1 VDD per access
and full device evaluations per eligible visit, including retries.

Target a [10× script speedup](../experiments.md) over the fastest passing
reference on 64 alternating writes to one cell in a 256 × 256 array.
Compare full reevaluation, selective updates and local stepping.
Refine global and local steps separately until disturbance peaks agree within
2 mV and transition brackets overlap. Synchronize
at wordline ramp endpoints. Check exchanged charge across bitline partitions
and retry on a shared grid when the two sides disagree beyond tolerance.
Reject any missed upset. Disable selective updates where they cost over 5%
on dense traces.
