# Competitive workloads

Choose a family or bring one we missed. These are proposed tests.
See [existing evidence](evidence.md) for runnable studies and
[experiments](experiments.md) for scoring. Compare with [ngspice](https://ngspice.sourceforge.io/index.html)
and [Xyce](https://xyce.sandia.gov/about-xyce/) wherever the equations and
analyses match. Add a specialist when available. Check correctness independently.

| Family | Starter → stress case | Independent checks | Specialist or baseline |
|---|---|---|---|
| Digital | Loaded CMOS inverter → near-threshold chains, sparse SRAM writes, dense multiplier | Check bits, rail margins and missing edges before delay, slew and energy. Refine the timing reference for both edges. | [PrimeSim XA](https://www.synopsys.com/implementation-and-signoff/ams-simulation/primesim-xa.html) |
| Precision analog | Matched mirror → differential pair at tiny input, compensated amplifier | Expect equal drain currents at equal terminal biases. Sweep output bias separately. Compare low-frequency gain to a centered DC slope. Check step settling. | [Spectre](https://www.cadence.com/en_US/home/resources/datasheets/spectre-simulation-platform-ds.html) |
| Extracted wiring | Two coupled RC branches → meshes with few nonlinear drivers | Check delay and peak victim voltage by matrix exponential, then refined unreduced simulation. Vary coupling and probe count separately. | [Spectre X](https://www.cadence.com/en_US/home/tools/custom-ic-analog-rf-design/circuit-simulation/spectre-x-simulator.html/) |
| Power conversion | Ideal continuous-conduction buck → fast switching with long feedback transients | Expect mean output = duty × input at ideal periodic steady state. Resolve ripple, load-step recovery and switching loss. Balance energy including storage. | [LTspice](https://www.analog.com/en/resources/design-tools-and-calculators/ltspice-simulator/lt-spice-demo-circuits.html) |
| RF | Driven series RLC → high-Q resonator, nonlinear mixer | Check complex gain by impedance division. Compare conversion gain and spurs over whole common periods. Refine harmonic balance and settled transient separately. | [Spectre RF](https://www.cadence.com/en_US/home/resources/datasheets/spectre-rf-option-ds.html) |
| Signal and power integrity | Matched lossless line → mismatch, coupled traces, package rail | Step 1 V through 50 Ω into a 50 Ω line. After one flight expect 0.5 V into 50 Ω or ⅔ V into 100 Ω. Refine crosstalk and simultaneous-switching droop. | [PrimeSim HSPICE](https://www.synopsys.com/glossary/what-is-circuit-simulation.html) |
| Scripted throughput | Inverter width sweep → chain growth, cell characterization across process, voltage, temperature, slew and load | Compare every result with a fresh solve. Shuffle cases and revisit a geometry bin after a temperature change. Count valid results per wall second. | [ngspice scripts](https://ngspice.sourceforge.io/extras.html), [Xyce sweeps](https://xyce.sandia.gov/files/xyce/Xyce_Users_Guide_7.7.pdf#page=83), fresh processes |

## Examples for selecting cases

- **Reveal coupling.** After the [RC calibration](experiments.md#first-experiment),
  drive one branch and hold the other low. Equal waveforms can hide a missing
  coupling capacitor.
- **Protect precision.** Sweep load on a six-stage chain and keep a current
  mirror using the same [model cards](models.md) in the comparison.
- **Separate activity from size.** On 2-, 4-, 8- and 16-bit ripple adders,
  compare single-input transitions, full carry and seeded simultaneous
  operand changes. Time sensitized arcs from input midpoint to the last
  expected-direction half-supply crossing in the output window. Record
  glitches, rails, switching fraction and location. Repeat 4 bits with
  parasitics. Vary fanout, repetition and duration independently.
