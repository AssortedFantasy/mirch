# Precision analog under feedback

Can an optimization preserve a digital edge yet lose the last 15 nV of ringing? This proposed test makes that error look like a 22 ns improvement in settling time. All targets below are analytic predictions.

## From matching to gain

Start with the inverter's [NMOS model](../models.md). Bias a diode-connected reference at 10 µA. Ground both sources and bodies, share the gate and force the copy's drain to the reference voltage. Compare **drain terminal currents**, since the bias source may also supply gate leakage. Require agreement within 10 pA. Sweep the copy's drain ±10 mV and restore it. Then use a matched differential pair with a 20 µA tail and equal drain biases. Swapping the two gate voltages must reverse the drain-current difference.

Isolate solver error with two cascaded voltage-controlled current sources as defined by [ngspice](https://ngspice.sourceforge.io/docs/ngspice-41-manual.pdf#page=101) and [Xyce](https://xyce.sandia.gov/files/xyce/Xyce_Reference_Guide_7.6.pdf#page=233). Each injects current into a parallel RC load to ground.

| Output | Injected current | R | C |
|---|---|---|---|
| x | 100 µS × e | 10 MΩ | 100 pF |
| y | 1 mS × x | 100 kΩ | 100 fF |

Open loop, set `e = (0.9 V + u) − 0.9 V + 5 µV` using distinct input nodes. Measure the null at −5 µV within 1 nV. Center a ±1 µV sweep there. Require the slope and low-frequency AC gain magnitude at 0.1 Hz to match 100,000 within 10 ppm.

## Settling and sensitivity

Remove the offset. Use `e = u − y`, both capacitors initially uncharged, and a 1 mV ideal step at zero. Run through 400 ns. With `D(s) = (1 + s·1 ms)(1 + s·10 ns)`, the transfer is `100000 / (D(s) + 100000)`. Expand the step response from its poles `−α ± jωd`. Bracket band crossings between successive extrema.

Measure [settling](https://www.ti.com/lit/an/sloa011b/sloa011b.pdf#page=21) within ±100 nV of `V∞ = 1 mV × 100000/100001`. After entering at 165.320 ns the output exits at 176.607 ns and settles at 187.072 ns. Require the exit and final entry within 0.5 ns. Refine internal steps and saved samples independently.

For the [sensitivity test](gradients.md), compute the inclusive half-band from the nominal fifth peak error `V∞ exp(−5πα/ωd)` (about 115.174 nV). Hold the unrounded value fixed while varying the second capacitance through 100 fF. The last excursion disappears at tangency. The settling derivative is undefined there. Flag any case where numerical uncertainty obscures which side the peak lies on.

Challenge uniform oversampling with dense output that locates extrema inside each accepted step and refines ambiguous intervals. Include the cost of finding those extrema. Resample a refined trace every 12.5 ns starting at zero. Both 175 ns and 187.5 ns are inside the band. The peak between them is outside it. Check that the coarse trace alone yields an uncertainty warning.

## Regeneration

Switch to `e = u + y`. From zero state, apply ±1 nV steps separately. The initial injected current is just ±0.1 pA. Refine voltage and current tolerances below the respective signals and confirm the crossing time stabilizes. Using `D(s) − 100000` in the denominator predicts either sign reaches 100 mV magnitude at 303.291 ns. Require correct polarity within 1 ns of prediction. Zero drive must remain unresolved. This [metastability](https://ieeexplore.ieee.org/abstract/document/58286) test covers early growth only. Compare [script times at matched error](../experiments.md), retaining every missed excursion and false decision.
