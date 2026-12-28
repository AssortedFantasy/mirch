# Signal and power integrity

Can Mirch accelerate a channel sweep without moving a reflection, reversing a crosstalk pulse or hiding a supply dip? Compare [ngspice transmission lines](https://ngspice.sourceforge.io/extras.html) and Xyce on shared cases. Add [HSPICE W-element and S-parameter models](https://www.synopsys.com/content/dam/synopsys/verification/datasheets/hspice-ds.pdf#page=4) when available.

## Follow the first reflection

Start at zero. Ramp an ideal source linearly from 0 to 1 V over 0.50–0.60 ns, then hold through 4 ns. Drive a grounded, lossless 50 Ω line through 50 Ω. Set flight time to 1 ns. The launched wave reaches 0.5 V and 10 mA. Count current toward the load as positive.

The [voltage reflection coefficient](https://www.bioee.ee.columbia.edu/courses/ee3082/pdf-docs/lab4.pdf#page=2) is Γ = (R − 50 Ω)/(R + 50 Ω). Sample the load at 2 ns. At the line input, after the source resistor, measure the change from 2 to 3 ns.

| Load R | Load voltage | Near-end ΔV | Near-end ΔI |
|---|---|---|---|
| 25 Ω | ⅓ V | −⅙ V | +10/3 mA |
| 50 Ω | ½ V | 0 | 0 |
| 100 Ω | ⅔ V | +⅙ V | −10/3 mA |

Require the midpoint of each load transition at 1.55 ns and each nonzero return at 2.55 ns. The matched source absorbs the return. Reject additional edges. Proposed limits are 1 ps, 1 mV and 20 µA. Shift the ramp by 3.7 ps to expose rounding to a sampling grid.

## Coupling and shared supply

After the [lumped RC check](extraction.md), try a synthetic matched pair. Transform the two launched voltages into their sum and difference divided by √2. Delay those modes by 1.2 and 1 ns respectively, then invert the transform at the receiver. Launch the same 0.5 V ramp on one trace only. The quiet far end must reach −250 mV at 1.65 ns and return to zero by 1.80 ns. Swapping delays reverses the pulse.

Feed four current sinks from 1 V through a shared 100 pH package inductance. Ramp each from 0 to 10 mA in 100 ps. Expect 40 mV droop during simultaneous ramps and 10 mV for nonoverlapping ramps by `L di/dt`. Add 0.1 Ω in series and 1 nF across the sinks. Compare peak droop and ringing against a refined independent RLC solution.

## Challenge a channel fit

[Run the transient replay](../../tests/channel_fit/README.md) for an explicit
delay plus real poles, an above-DC VNA resonance, a CMOS receiver eye and
the lossy-line counterexample.

Generate a matched reciprocal 50 Ω [Touchstone two-port](https://www.ibis.org/touchstone_ver2.1/) with `S21 = S12 = exp(−s·1 ns)/(1 + s·100 ps)` at `s = j2πf`, DC through 20 GHz every 10 MHz. Check complex values halfway between samples. A unit incident step must produce zero before 1 ns and half amplitude at 1 ns + 100 ps × ln 2.

Compare explicit delay plus a fitted pole against fitting the entire response. Check the rational part for stable poles and [passivity between samples](https://www.sintef.no/en/software/vector-fitting/downloads/mft-nnls/). Reject a 1.02× gain variant whose largest singular value exceeds one at DC.

Reverse the delay. On a 10 MHz grid, a 1 ns advance has exactly the same samples as a 99 ns delay. Report the ambiguity if only those samples are available. Use the known fixture delay range and withheld half-grid frequencies to expose the advance. Scale to 64 lanes over 10,000 bits. Include fitting, history storage and repeat runs in the [speed–error comparison](../experiments.md).
