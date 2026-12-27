# Can the same TL072 drive both loads?

A ±2 V output into 100 Ω takes 20 mA per channel before feedback
current. Into 50 Ω it takes 40 mA. In this model a 1 kΩ transresistance
compares output current against ±25 V references through diodes. Expect
the first load to work and the second to clip near 1.25 V, even though
both voltages are far from the rails.

## Replay

Use the [ngspice 47 reference setup](../../docs/references.md) and a
built Mirch. The setup can fetch the pinned sources if needed.

```sh
python3 tools/references.py install --fetch -j4
python3 bench/macromodel/run.py --mirch out/mirch --report out/tl072.json
```

For existing installations pass `--ngspice PATH` and `--model PATH`.
Use `--reference-only` to check the controls without running Mirch.
The driver expects the original `examples/optran/models/TL072.301`
from ngspice commit `a80f6e3e95d51534905b1f23410a951802666656`,
SHA-256 `d57b9f93bcbb4bf03794ca35678670c728e3a6fb320a3beaf119cf6fe8f314a6`.
It verifies the bytes including CRLF before executing either simulator.
The part file stays outside Git. To debug one case, copy a wrapper and
the original part file into a scratch directory together.

Each case uses the same model, wiring, load and source cards in both
engines. Only analysis and measurement requests change. A fresh process
per solve uses one OpenMP thread and a 30 s timeout. The original
eight cases run at 27 °C.
The script is silent on success. It attempts all cases and exits nonzero
on a refusal, solve failure, incomplete output, wrong decision or excess
error. The JSON preserves binary and input hashes, both reference
readings, individual errors, times and peak child RSS on Linux.
Treat the times as diagnostics. ngspice also writes a waveform.

## Eight decisions

These are model predictions at ±15 V, with both gain stages sharing
rails in [pair.cir](pair.cir). The pair uses separate instances with
gains +2 and −2. The reference values below are from ngspice 47 with
KLU and XSPICE.

| Test | Requirement | Reference |
| --- | --- | --- |
| [Follower](follower.cir), 1 kΩ | 1 V ±1 mV | 0.999977775 V |
| [Translated](translate.cir), 1 kΩ | Same drop after shifting both supplies, signal and load return by 5 V | 0.999977775 V |
| Pair, 100 Ω each | +2 and −2 V within 1 mV | +1.999897, −1.999862 V |
| Pair, 50 Ω each | Same targets | +1.279908, −1.278824 V |
| [Gain](gain.cir), 100 pF | At most 1.2 V/V at 2 MHz | 1.072860 V/V at −42.9374° |
| Gain, 1 nF | Same limit | 2.233398 V/V at −132.8793° |
| [Step](step.cir), 100 pF | Stay within 1.100 ±0.001 V from 600 ns to 2 µs | 1.099942 to 1.100136 V |
| Step, 1 nF | Same window | 1.068621 to 1.117876 V |

At DC the load capacitors are open. With 150 Ω internal output resistance
and a 1 kΩ load, their passive pole moves from about 12.2 MHz to 1.22 MHz,
inside the feedback loop. Expect the heavier load to ring more. The
1.2 V/V limit and 600 ns window were chosen after viewing the reference
to expose this difference. The input rises from 1 to 1.1 V over 100–120 ns.
The comparison includes the peak over the full trace as well as both
extrema in the window. It samples one AC frequency and establishes no
global peak or stability bound.

The reference varies GMIN from 10⁻¹⁴ to 10⁻¹⁶ S. For transients it also
halves the Gear 2 maximum step from 500 to 250 ps. The
[trace reader](../unfamiliar/reference.py) checks the grid, stop time and
finite samples and interpolates the window boundaries. The largest
change in a transient extremum was 1.68 µV. Reference movement must fit
one fifth of each comparison budget. The budgets are 10 µV DC, 250 nA
in the signed internal output sensor currents, 0.0001 V/V, 0.01° and
20 µV for transient extrema. All decisions must also agree.

## What changed

Before scoped model support, all eight runs stopped at the local model declaration on
line 40. The initial comparison had seven cases.
The translation case came later because symmetric rails always put
the internal reference at zero. The first JFET build
completed the original follower, the clipped pair and both transients.
Their largest transient discrepancy was 0.615 µV. The translated
follower, 100 Ω pair and both AC solves stopped at `E_BACKWARD`.

Recovering tiny branch currents from local rows and rechecking all
equations completed all eight. In the replay with executable SHA-256
beginning `efee3d32`, maximum differences were 11.2 nV on DC voltage,
0.225 nA on sensor current, 5.05 × 10⁻¹⁰ V/V on gain, 1.67 × 10⁻⁸°
on phase and 0.615 µV on the transient extrema.

The [offline regression](../../tests/affine/check.py) uses a 1 V AC
drive and a 10²⁰⁰ Ω resistor in place of the reverse-biased path. The
two grounded sensors must carry −10⁻²⁰⁰ A and +3 × 10⁻²⁰⁰ A. A relative
check with zero absolute tolerance catches a lost branch. Run
`python3 tools/test.py cli/affine` without either external dependency.

## Additional controls

The original eight stay comparable. Add either flag or both to extend
the comparison. The same DC budgets apply.

```sh
python3 bench/macromodel/run.py --dual --cold --report out/tl072-extended.json
```

* `--dual` repeats the two [pair loads](dual.cir) through the original
  `TL072-dual.lib` beside `TL072.301`, SHA-256
  `f1caceed9a94c9335395dfd9b655996567ec85806be03abba61b2f74bf80ad12`.
  The package includes the part inside a subcircuit definition.
  Both channel voltages and the two nested signed currents matched the
  standalone pair on the development build with SHA-256 prefix
  `8b1b09ff`. Merely reading the package would miss a crossed channel.
* `--cold` asks the [follower](cold.cir) to reach −3 V within 1 mV
  into 100 Ω at −40 °C. Expect clipping because this requires 30 mA.
  The first build stopped at `E_CONVERGENCE`. With DC continuation
  from zero input drive, build `f86e5808` returned −2.578035859 V
  and −25.780358592 mA, within 19 nV and 0.181 nA of ngspice 47.

Add `--sweep` to repeat the comparison with 42 DC biases and 140 AC
responses. The full `--dual --cold --sweep` replay runs 193 cases.
The extra sweeps compare measurements directly against the same budgets.
They have no preset design verdict. Their `predicted_accept` is null.

* At −40, 27 and 125 °C, drive −12 through 12 V into 100 Ω or 1 kΩ.
  The largest DC differences from refined ngspice were 29.24 nV on the
  output and 0.295 nA on the internal current sensor.
* Change feedback, remove the load capacitor or use 10 pF to 1 nF, and
  measure at five frequencies from 1 Hz to 10 MHz. With 0.25 V input,
  a gain of 101 would demand 25.25 V from a 15 V rail. The AC result
  measures the slope about the resulting bias. Worst differences were
  7.81 × 10⁻⁸ V/V and 1.30 × 10⁻⁶ degrees.

The sweep directs ngspice to try source stepping if Newton stalls.
For AC the initial output estimate uses the ideal gain times the DC
drive, capped at 12 V. Ngspice releases that estimate before solving
the original equations. Without it the saturated cases triggered
reference continuation warnings. The runner rejects warning logs.

All of these controls exercise the same 1989 PARTS model from the
ngspice examples. Agreement says little about other libraries, modern
silicon, safe drive current or data-sheet accuracy at low temperature.
