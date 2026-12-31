# Ronna V3 circuit replays

The next campaign is [Quecto V3](../quecto/README.md).

The external Ronna V3 campaign reported 29 cases against `afbe1b5`.
On that revision 24 requests returned errors here, one sensitivity was
incomplete and two transients or periodic solves exceeded a 45 s limit.
The rectifier (05) completed in 18.6 s and the ring (14) in 9.8 s.
Their original cutoff was 10 s. Filenames preserve the reports.

The [opt-in replay](replay.py) now checks 18 numerical solutions, six
channel fits and five outstanding diagnostics. It reuses the identical
[Quetta](../quetta/README.md) decks for 11–13. Use a [BSIM4 build](../../docs/models.md)
and the [public ASAP7 process](../../docs/pdk.md) for the full run.
Omit `--asap7` to skip 06. Controls and temporary model sections stay in
temporary directories. Times include the controls.

```sh
MIRCH_THREADS=1 python3 tests/ronna/replay.py out/mirch-models --asap7 out/process/asap7-corners --jobs 4
python3 tests/ronna/replay.py out/mirch --case 3 --case 5 --case 23
```

## What the checks measure

| Cases | Evidence and limits |
|---|---|
| 01 | The third scaled derivative of a sine vanishes at 2.25 µs. Move the endpoint to 2 µs to check the sign and peak −(0.2π)³ V. [Smooth derivative chains](../behavior/README.md) can still overflow at high order. |
| 02 | The [width derivative](../gradients/shared.md) is −241321.88 V/m. Cold runs with ±1 nm width edits and a 125 fs step ceiling give −241322.09 V/m. Replaying time proposals still requires each perturbed solve to accept them. |
| 03, 17, 18 | The resonant divider and isolated bridges give 5.62584, 29.62877 and 209.73956 V. Tighter BDF gives 5.62542, 29.62877 and 209.73943 V. Reversing the return and changing 1 MΩ to 1 kΩ leaves both isolated outputs unchanged. Trapezoidal at default tolerance differs by 65 mV on 18. |
| 04, 05 | [Tank and bridge checks](../bdf/README.md) reverse the kick and test when the circuit needs an endpoint derivative. The late tank peak is 157.763 V versus 157.752 V at 100× refinement. The 12-pulse output is 214.87995 V versus 214.8802 V with ngspice Gear. |
| 06 | The initial current ramp causes a common voltage shift. [Three methods](../corner/cmg.py) give 562.09 ps for the loaded TT period versus 561.99 ps for the bare LC. The 2 ns run cannot establish sustained oscillation. |
| 07, 20 | The Colpitts collector averages 5 V by volt-second balance at 52.04652 ns per cycle. In the AC-coupled amplifier a slow stable mode needs a contraction check at power 262144. Output noise agrees with stationary analysis at 1.03893 × 10⁻¹⁵ V²/Hz. |
| 09, 10, 21–23, 29 | Check [withheld frequencies and passivity](../channel_fit/README.md) plus DC transmission, crosstalk or reflection from the circuit. Additional shifted-frequency checks against the original circuits gave worst complex S errors below 7 × 10⁻¹⁵ on the lines and 3 × 10⁻⁹ on the filters. These checks share a simulator. |
| 14, 15 | The fifth rising edge at 0.6 V is 3.75891648 ns versus 3.75891706 ns in ngspice Gear. The PLL control voltage at 2.9 µs is 394.984644 mV with automatic BDF and 394.984595 mV with SDIRK2. Replacing the integrator with a driven 1 F capacitor in ngspice gives 394.984598 mV. This sample cannot establish lock. |
| 16, 19 | Halving relative tolerance on the inverter changes the 100.529 V peak by 0.12 mV or less. Fourfold refinement on the buck-boost circuit changes the two output averages by less than 6 µV. |
| 24 | The two-tone cascode originally had no measurements. The replay also measures 2.40 and 2.41 GHz and the 2.39 and 2.42 GHz products. The latter are 4.72460 and 4.95994 µV versus 4.72456 and 4.95988 µV from an ngspice transient at 0.25 ps over 50–150 ns. Both engines report conductance resets. |
| 25–27 | [BDF winding checks](../bdf/README.md) compare averages to 20× refinement. Switching detail is harder. At 55 sampled times on 27 the secondary can move 0.30 V even when the average changes by less than 1 µV. Its reset winding is labeled inverted but wired in phase. In the first 30 µs reversing only that winding changes the modeled switch peak from 1727 V to 604 V. The replay keeps the supplied polarity. |

## Case 14 at clamp release

Run `python3 tests/ronna/replay.py out/mirch-models --case 14`. On
`7ae62a1` the original ring failed at zero time on Linux arm64. Changing
all NMOS widths from 2 to 1.95 µm and all loads from 10 to 8 fF exposed
the same `E_SWITCH` on x86-64. At the last NMOS the intrinsic drain
and source moved together. Rounding changed which was higher, so BSIM4
interchanged the terminal computed by charge conservation. On arm64 the
drain charge changed by 8.84 × 10⁻³⁴ C, smaller than a rounding unit
of the opposing gate and body charges near 2.62 × 10⁻¹⁶ C.

The [event check](../../src/event_charge.cpp) includes the operands of
that sum only for the device's intrinsic drain and source on reversal.
The original ring now gives a 931.34372 ps period on arm64. Both CPUs
give 898.61713 ps to within 0.00001 ps on the lighter ring. In ngspice
47 Gear with `maxord=2 reltol=1e-6 vntol=1e-9 abstol=1e-12 itl4=100`,
halving the step ceiling from 0.1 to 0.05 ps moved the latter period
from 898.61727 to 898.61716 ps. Measure between the fifth and sixth
0.6 V rising crossings of n1. Both simulators share BSIM4 device laws.

The fix leaves other projection failures open. For a startup screen set
`.tran to=1f` and cross NMOS widths 1.95, 1.99, 2, 2.01, 2.05 µm with
loads 8, 10, 12 fF, supplies 1.18, 1.2, 1.22 V and temperatures 0, 27,
80 °C. The 135 cases lost all 33 arm64 and 21 x86-64 charge refusals.
The 36 and 33 respective `E_CONVERGENCE` failures remained.

## Still open

* **08** spends 588,413 steps on warmup and 390,034 on the first period.
  Only 21,553 remain for the second trial. The first trial loses 180.32 mV
  at the output, consistent with the 3.96 µC lost by the 22 µF capacitor
  in a separate transient between 200 and 210 µs. The full Newton update
  of −3.56 V at the output would also drive the junction hundreds of volts
  forward. Shortening the update avoids that device error. The orbit and
  periodic AC response remain unverified.
* **11–13** retain the two [gate-current harmonic diagnostics](../rf/README.md)
  and a failed oscillator phase search. The Quetta controls use explicit
  changes to the current model or observation window.
* **28** moves about −2.65 mV between equal drive phases at 500 and 600 ns.
  The full Newton step would change the output by −1.41 V. The next trial
  stalls within a femtosecond. A longer transient reverses direction.
  Between 3 and 4 µs (ten drive periods), the output rises by 147.91 mV
  versus 147.95 mV with ngspice 47 Gear (100 ps ceiling, `reltol=1e-6`,
  `vntol=1e-9`, `abstol=1e-12`). Both report contact conductance resets.

### Does a quiet output imply a repeating cycle?

Run `python3 tests/ronna/replay.py out/mirch-models --case 8 --case 28`
for both [shooting diagnostics](../../docs/shooting.md#restarting-on-a-crossing)
and the short transient controls. To check the flyback later, change
its transient to `.tran to=2m maxsteps=20000000` and measure `v(out)`
and `v(sw)` at 1800 and 1810 µs. On `e0ede08`, the output changed by
−0.11 mV while the switch voltage fell 6.25 V. With `tran.rtol=2.5e-6`
and `tran.atol=2.5e-9` the switch fell 4.21 V. The late switch voltage
also depends on the method in ngspice 47. Gear saw less than 1 mV
change versus 2.04 V for trapezoidal at a 1 ns ceiling with
`reltol=1e-5 itl4=100`. Gear stopped at 110 µs with the tighter
tolerances used for 28 and the default iteration limit. These startup
observations establish neither a subharmonic nor the absence of a
possibly unstable one-period solution.

Default solves above use automatic dispatch. Explicit alternative methods
can still reach the step limit. These are modeled circuit checks, with no
bench measurements.
